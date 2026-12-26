//! Discrete exterior calculus (DEC) of U(1) phase fields on oriented triangle meshes.
//!
//! Lean spec: `proof/CartanDecTopology.lean`; engine: `code/eeg_topology/cartan_dec_eeg_engine.py`.
//! A 1-cochain stores one value per canonical edge `(lo, hi)` and the reversed edge reads its
//! exact negation, so antisymmetry (`wrapOriented_antisymm`) and the shared-edge cancellation of
//! discrete Stokes (`wrapped_stokes_adjacent_triangles`) hold bit-for-bit, branch cut included.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use std::fmt;

/// Largest accepted distance (radians) of a wrapped triangle holonomy from the lattice `2 pi Z`.
pub const QUANT_TOL: f64 = 1e-9;

/// Lean `wrapInt`: principal value of `d` in `(-m, m]` for period `2m`.
/// `None` if `m <= 0` or on `i64` overflow.
pub fn wrap_int(m: i64, d: i64) -> Option<i64> {
    if m <= 0 {
        return None;
    }
    let r = d.checked_add(m)?.checked_sub(1)?.checked_rem_euclid(m.checked_mul(2)?)?;
    r.checked_sub(m)?.checked_add(1)
}

/// Lean `wrapPy`, the engine's float convention `(d + m) mod 2m - m`, with range `[-m, m)`.
pub fn wrap_py(m: i64, d: i64) -> Option<i64> {
    if m <= 0 {
        return None;
    }
    d.checked_add(m)?.checked_rem_euclid(m.checked_mul(2)?)?.checked_sub(m)
}

/// Lean `wrapOriented`: on the cut the sign follows vertex order, `+m` from lower to higher index.
pub fn wrap_oriented(m: i64, i: usize, j: usize, d: i64) -> Option<i64> {
    let w = wrap_int(m, d)?;
    Some(if w == m && i >= j { -m } else { w })
}

/// Lean `wrappedCurv`: wrapped holonomy of the triangle `(pi, pj, pk)`; always one of
/// `-2m`, `0`, `2m` (Lean `wrapped_holonomy_quantized`).
pub fn wrapped_curv(m: i64, pi: i64, pj: i64, pk: i64) -> Option<i64> {
    let a = wrap_int(m, pj.checked_sub(pi)?)?;
    let b = wrap_int(m, pk.checked_sub(pj)?)?;
    let c = wrap_int(m, pi.checked_sub(pk)?)?;
    a.checked_add(b)?.checked_add(c)
}

/// Engine `wrap_angle`: principal value in `[-pi, pi)`; a non-finite input yields `NaN`.
pub fn wrap_angle(d: f64) -> f64 {
    let w = (d + PI).rem_euclid(TAU) - PI;
    // `rem_euclid` can round up to exactly `TAU` for tiny negative arguments: fold that onto `-pi`.
    if w >= PI {
        w - TAU
    } else {
        w
    }
}

/// Engine `wrap_edge` (Lean `wrapOriented`): wrapped 1-form on `src -> dst`. On the cut the sign
/// follows vertex order (`+pi` from lower to higher index), so reversing an edge negates it.
pub fn wrap_edge(d: f64, src: usize, dst: usize) -> f64 {
    let w = wrap_angle(d);
    if w == -PI && src < dst {
        PI
    } else {
        w
    }
}

/// Fail-closed refusals of mesh construction and cochain evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DecError {
    /// The mesh has no faces.
    EmptyMesh,
    /// A face names a vertex outside `0..n_vertices`.
    VertexOutOfRange {
        /// Offending face.
        face: usize,
    },
    /// A face repeats a vertex (Lean hypothesis `i ≠ j` of `wrapOriented_antisymm`).
    DuplicateVertex {
        /// Offending face.
        face: usize,
    },
    /// A directed edge occurs twice: faces are not coherently oriented or the mesh is not a
    /// surface, so discrete Stokes would not hold.
    InconsistentOrientation {
        /// Face repeating an earlier directed edge.
        face: usize,
    },
    /// A cochain has the wrong length.
    LengthMismatch {
        /// Required length.
        expected: usize,
        /// Supplied length.
        got: usize,
    },
    /// A cochain entry (input, or an edge difference that overflowed) is NaN or infinite.
    NonFinite {
        /// Index of the first bad entry.
        index: usize,
    },
    /// A wrapped holonomy is farther than [`QUANT_TOL`] from `-2 pi`, `0` or `2 pi`.
    QuantizationDefect {
        /// Offending face.
        face: usize,
    },
}

impl fmt::Display for DecError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "cartan-dec guard refused input: {self:?}")
    }
}

impl std::error::Error for DecError {}

/// Coherently oriented triangle mesh (a 2-dimensional Delta-complex) with canonical edges.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TriMesh {
    n_vertices: usize,
    faces: Vec<[usize; 3]>,
    /// Canonical edges `(lo, hi)` in first-appearance order; the index is the 1-cochain slot.
    edges: Vec<(usize, usize)>,
    /// Per face: `(edge index, traversed lo -> hi)` for its three directed edges.
    face_edges: Vec<[(usize, bool); 3]>,
    /// Directed boundary edges, i.e. edges with exactly one incident face.
    boundary: Vec<(usize, bool)>,
}

impl TriMesh {
    /// Validates `faces` over vertices `0..n_vertices`: non-empty, indices in range, three
    /// distinct vertices per face, and no directed edge used twice (coherent orientation, at
    /// most two faces per edge).
    pub fn new(n_vertices: usize, faces: &[[usize; 3]]) -> Result<Self, DecError> {
        if faces.is_empty() {
            return Err(DecError::EmptyMesh);
        }
        let mut directed = BTreeSet::new();
        let mut edge_index: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let mut edges: Vec<(usize, usize)> = Vec::new();
        let mut incidence: Vec<u8> = Vec::new();
        let mut face_edges = Vec::new();
        for (face, f) in faces.iter().enumerate() {
            if f.iter().any(|&v| v >= n_vertices) {
                return Err(DecError::VertexOutOfRange { face });
            }
            if f[0] == f[1] || f[1] == f[2] || f[2] == f[0] {
                return Err(DecError::DuplicateVertex { face });
            }
            let mut slots = [(0, true); 3];
            for (slot, (a, b)) in slots.iter_mut().zip([(f[0], f[1]), (f[1], f[2]), (f[2], f[0])]) {
                if !directed.insert((a, b)) {
                    return Err(DecError::InconsistentOrientation { face });
                }
                let key = (a.min(b), a.max(b));
                let fresh = edges.len();
                let e = *edge_index.entry(key).or_insert(fresh);
                if e == fresh {
                    edges.push(key);
                    incidence.push(0);
                }
                incidence[e] += 1;
                *slot = (e, a < b);
            }
            face_edges.push(slots);
        }
        let boundary = face_edges
            .iter()
            .flatten()
            .copied()
            .filter(|&(e, _)| incidence[e] == 1)
            .collect();
        Ok(Self { n_vertices, faces: faces.to_vec(), edges, face_edges, boundary })
    }

    /// Number of vertices `V` (isolated vertices included).
    pub fn n_vertices(&self) -> usize {
        self.n_vertices
    }

    /// Oriented faces, in input order.
    pub fn faces(&self) -> &[[usize; 3]] {
        &self.faces
    }

    /// Canonical edges `(lo, hi)`; position `e` is slot `e` of every 1-cochain.
    pub fn edges(&self) -> &[(usize, usize)] {
        &self.edges
    }

    /// Euler characteristic `chi = V - E + F`.
    pub fn euler_characteristic(&self) -> i64 {
        self.n_vertices as i64 - self.edges.len() as i64 + self.faces.len() as i64
    }

    /// Betti numbers `[b0, b1, b2]` over `Z/2`. They equal the rational ones because coherent
    /// orientation is enforced (orientable surfaces have torsion-free homology).
    pub fn betti(&self) -> [usize; 3] {
        fn root(parent: &mut [usize], mut x: usize) -> usize {
            while parent[x] != x {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            x
        }
        let mut parent: Vec<usize> = (0..self.n_vertices).collect();
        let mut b0 = self.n_vertices;
        for &(a, b) in &self.edges {
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            if ra != rb {
                parent[ra] = rb;
                b0 -= 1;
            }
        }
        // rank of the boundary map d2 (F x E over GF(2), rows packed into u64 words)
        let words = self.edges.len().div_ceil(64);
        let mut rows: Vec<Vec<u64>> = self
            .face_edges
            .iter()
            .map(|slots| {
                let mut row = vec![0_u64; words];
                for &(e, _) in slots {
                    row[e / 64] |= 1 << (e % 64);
                }
                row
            })
            .collect();
        let mut rank = 0;
        for col in 0..self.edges.len() {
            let (w, bit) = (col / 64, 1_u64 << (col % 64));
            let Some(p) = (rank..rows.len()).find(|&r| (rows[r][w] & bit) != 0) else {
                continue;
            };
            rows.swap(rank, p);
            let pivot = rows[rank].clone();
            for row in rows.iter_mut().skip(rank + 1) {
                if (row[w] & bit) != 0 {
                    row.iter_mut().zip(&pivot).for_each(|(x, y)| *x ^= *y);
                }
            }
            rank += 1;
        }
        let (v, e, f) = (self.n_vertices, self.edges.len(), self.faces.len());
        // rank d1 = V - b0;  b1 = (E - rank d1) - rank d2;  b2 = F - rank d2
        [b0, e - (v - b0) - rank, f - rank]
    }

    /// Exterior derivative `d0` (Lean `edgeForm`): `phi[hi] - phi[lo]` on every canonical edge.
    pub fn d0(&self, phi: &[f64]) -> Result<Vec<f64>, DecError> {
        self.cochain(phi, false)
    }

    /// Wrapped `d0`: engine `wrap_edge(phi[hi] - phi[lo], lo, hi)` on every canonical edge.
    pub fn d0_wrapped(&self, phi: &[f64]) -> Result<Vec<f64>, DecError> {
        self.cochain(phi, true)
    }

    fn cochain(&self, phi: &[f64], wrapped: bool) -> Result<Vec<f64>, DecError> {
        check(phi, self.n_vertices)?;
        let omega: Vec<f64> = self
            .edges
            .iter()
            .map(|&(a, b)| {
                let step = phi[b] - phi[a];
                if wrapped {
                    wrap_edge(step, a, b)
                } else {
                    step
                }
            })
            .collect();
        check(&omega, self.edges.len())?;
        Ok(omega)
    }

    /// Exterior derivative `d1` (Lean `triSum`): circulation of `omega` around every face.
    pub fn d1(&self, omega: &[f64]) -> Result<Vec<f64>, DecError> {
        check(omega, self.edges.len())?;
        Ok(self
            .face_edges
            .iter()
            .map(|slots| slots.iter().map(|&(e, forward)| signed(omega[e], forward)).sum::<f64>())
            .collect())
    }

    /// Left side of discrete Stokes: compensated sum of `d1(omega)` over all faces.
    pub fn total_curvature(&self, omega: &[f64]) -> Result<f64, DecError> {
        Ok(neumaier(self.d1(omega)?))
    }

    /// Right side of discrete Stokes: compensated circulation of `omega` around the oriented
    /// boundary; `0` on a closed surface.
    pub fn boundary_circulation(&self, omega: &[f64]) -> Result<f64, DecError> {
        check(omega, self.edges.len())?;
        Ok(neumaier(self.boundary.iter().map(|&(e, forward)| signed(omega[e], forward))))
    }

    /// Vortex charge per face, `round(d1(wrapped d0 phi) / 2 pi)`, in `-1..=1` (Lean
    /// `wrapped_holonomy_quantized`); fails closed off the integer lattice.
    pub fn winding_numbers(&self, phi: &[f64]) -> Result<Vec<i32>, DecError> {
        let curv = self.d1(&self.d0_wrapped(phi)?)?;
        curv.iter()
            .enumerate()
            .map(|(face, &c)| {
                let q = (c / TAU).round();
                if (c - q * TAU).abs() <= QUANT_TOL && q.abs() <= 1.0 {
                    Ok(q as i32)
                } else {
                    Err(DecError::QuantizationDefect { face })
                }
            })
            .collect()
    }
}

fn signed(w: f64, forward: bool) -> f64 {
    if forward {
        w
    } else {
        -w
    }
}

fn check(x: &[f64], expected: usize) -> Result<(), DecError> {
    if x.len() != expected {
        return Err(DecError::LengthMismatch { expected, got: x.len() });
    }
    match x.iter().position(|v| !v.is_finite()) {
        Some(index) => Err(DecError::NonFinite { index }),
        None => Ok(()),
    }
}

/// Neumaier-compensated summation, so Stokes residuals measure geometry, not accumulation order.
fn neumaier(xs: impl IntoIterator<Item = f64>) -> f64 {
    let (mut sum, mut comp) = (0.0_f64, 0.0_f64);
    for x in xs {
        let t = sum + x;
        comp += if sum.abs() >= x.abs() { (sum - t) + x } else { (x - t) + sum };
        sum = t;
    }
    sum + comp
}

/// Lean `noDupStrings`, generalized: `true` iff no item occurs twice (duplicate-label guard).
pub fn no_duplicates<T: Ord>(items: &[T]) -> bool {
    let mut seen = BTreeSet::new();
    items.iter().all(|x| seen.insert(x))
}

/// BioSemi64 ABC -> 10-20 montage (Lean `biosemi64Table`, engine `BIOSEMI64_ABC_MAP`).
pub const BIOSEMI64: [(&str, &str); 64] = [
    ("A1", "Fp1"), ("A2", "AF7"), ("A3", "AF3"), ("A4", "F1"), ("A5", "F3"), ("A6", "F5"),
    ("A7", "F7"), ("A8", "FT7"), ("A9", "FC5"), ("A10", "FC3"), ("A11", "FC1"), ("A12", "C1"),
    ("A13", "C3"), ("A14", "C5"), ("A15", "T7"), ("A16", "TP7"), ("A17", "CP5"), ("A18", "CP3"),
    ("A19", "CP1"), ("A20", "P1"), ("A21", "P3"), ("A22", "P5"), ("A23", "P7"), ("A24", "P9"),
    ("A25", "PO7"), ("A26", "PO3"), ("A27", "O1"), ("A28", "Iz"), ("A29", "Oz"), ("A30", "POz"),
    ("A31", "Pz"), ("A32", "CPz"), ("B1", "Fpz"), ("B2", "Fp2"), ("B3", "AF8"), ("B4", "AF4"),
    ("B5", "AFz"), ("B6", "Fz"), ("B7", "F2"), ("B8", "F4"), ("B9", "F6"), ("B10", "F8"),
    ("B11", "FT8"), ("B12", "FC6"), ("B13", "FC4"), ("B14", "FC2"), ("B15", "FCz"), ("B16", "Cz"),
    ("B17", "C2"), ("B18", "C4"), ("B19", "C6"), ("B20", "T8"), ("B21", "TP8"), ("B22", "CP6"),
    ("B23", "CP4"), ("B24", "CP2"), ("B25", "P2"), ("B26", "P4"), ("B27", "P6"), ("B28", "P8"),
    ("B29", "P10"), ("B30", "PO8"), ("B31", "PO4"), ("B32", "O2"),
];

/// Lean `List.lookup` on [`BIOSEMI64`].
pub fn biosemi64_lookup(abc: &str) -> Option<&'static str> {
    BIOSEMI64.iter().find(|&&(key, _)| key == abc).map(|&(_, ten20)| ten20)
}
