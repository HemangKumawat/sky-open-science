/* SKY Open Science v1.1.0 — Core Interactive Grapher Chrome, Accessibility & Export (MIT) */
(() => {
  'use strict';

  const SKY = (window.SKY = {
    csvBuilders: {},
    esc(s) {
      return String(s).replace(/[&<>"']/g, c => ({
        '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'
      }[c]));
    },
  });

  /* ---------- Toast ---------- */
  const toastEl = document.getElementById('toast');
  let toastTimer = null;
  SKY.toast = function (msg) {
    if (!toastEl) return;
    toastEl.textContent = msg;
    toastEl.classList.add('show');
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => toastEl.classList.remove('show'), 2400);
  };

  /* ---------- Floating SVG Tooltip ---------- */
  const tipEl = document.getElementById('chart-tooltip');
  SKY.bindTooltips = function (svgEl) {
    if (!svgEl || !tipEl) return;
    const targets = svgEl.querySelectorAll('[data-tip]');
    targets.forEach(node => {
      node.style.cursor = 'pointer';
      const show = ev => {
        const title = node.getAttribute('data-tip-title') || '';
        const body = node.getAttribute('data-tip') || '';
        tipEl.innerHTML = (title ? `<strong>${SKY.esc(title)}</strong>` : '') + SKY.esc(body).replace(/\n/g, '<br>');
        tipEl.classList.add('show');
        const x = (ev.clientX || 200) + 14;
        const y = (ev.clientY || 200) - 10;
        const maxX = window.innerWidth - tipEl.offsetWidth - 12;
        const maxY = window.innerHeight - tipEl.offsetHeight - 12;
        tipEl.style.left = Math.max(8, Math.min(x, maxX)) + 'px';
        tipEl.style.top = Math.max(8, Math.min(y, maxY)) + 'px';
      };
      const hide = () => tipEl.classList.remove('show');
      node.addEventListener('pointerenter', show);
      node.addEventListener('pointermove', show);
      node.addEventListener('pointerleave', hide);
      node.addEventListener('focus', show);
      node.addEventListener('blur', hide);
    });
  };

  /* ---------- CSV & SVG Downloads + Embed Snippet ---------- */
  SKY.downloadCSV = function (filename, headers, rows) {
    const csvCell = v => {
      const s = v == null ? '' : String(v);
      return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
    };
    const lines = [headers.map(csvCell).join(',')].concat(
      rows.map(r => r.map(csvCell).join(','))
    );
    const blob = new Blob([lines.join('\n') + '\n'], { type: 'text/csv;charset=utf-8' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    SKY.toast(`Downloaded ${filename}`);
  };

  SKY.downloadSVG = function (svgId, filename) {
    const svg = document.getElementById(svgId);
    if (!svg) return;
    const clone = svg.cloneNode(true);
    clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
    const vb = (clone.getAttribute('viewBox') || '0 0 960 320').split(/\s+/);
    const bg = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
    bg.setAttribute('x', vb[0] || '0');
    bg.setAttribute('y', vb[1] || '0');
    bg.setAttribute('width', vb[2] || '960');
    bg.setAttribute('height', vb[3] || '320');
    bg.setAttribute('fill', '#ffffff');
    clone.insertBefore(bg, clone.firstChild);
    const blob = new Blob([new XMLSerializer().serializeToString(clone)], { type: 'image/svg+xml;charset=utf-8' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = filename || `${svgId}.svg`;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    SKY.toast(`Downloaded ${filename || svgId + '.svg'}`);
  };

  SKY.copyEmbed = function (embedId) {
    const url = `https://hemang.science/sky-open-science/?embed=${encodeURIComponent(embedId)}`;
    const snippet = `<iframe src="${url}" width="100%" height="660" style="border:0;" loading="lazy" title="SKY Open Science: ${embedId}"></iframe>`;
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(snippet).then(() => SKY.toast(`Copied <iframe> embed for "${embedId}"`)).catch(() => SKY.toast(url));
    } else {
      SKY.toast(`Embed URL: ${url}`);
    }
  };

  /* ---------- Accessible Per-Card OWID Tabs (modern-web-guidance compliant) ---------- */
  function wireCardTabs() {
    document.querySelectorAll('.grapher-card').forEach(card => {
      const tabs = Array.from(card.querySelectorAll('.grapher-tablist [role="tab"]'));
      const panes = Array.from(card.querySelectorAll('.grapher-body > [role="tabpanel"]'));

      function select(tab, moveFocus) {
        const key = tab.dataset.tab;
        tabs.forEach(t => {
          const active = t === tab;
          t.setAttribute('aria-selected', String(active));
          t.tabIndex = active ? 0 : -1;
        });
        panes.forEach(p => {
          if (p.dataset.pane === key) p.removeAttribute('hidden');
          else p.setAttribute('hidden', 'until-found');
        });
        if (moveFocus) tab.focus();
      }

      tabs.forEach((tab, i) => {
        tab.addEventListener('click', () => select(tab, false));
        tab.addEventListener('keydown', e => {
          let next = null;
          if (e.key === 'ArrowRight') next = tabs[(i + 1) % tabs.length];
          else if (e.key === 'ArrowLeft') next = tabs[(i - 1 + tabs.length) % tabs.length];
          else if (e.key === 'Home') next = tabs[0];
          else if (e.key === 'End') next = tabs[tabs.length - 1];
          if (next) { e.preventDefault(); select(next, true); }
        });
      });
      panes.forEach(p => {
        p.addEventListener('beforematch', () => {
          const matchTab = tabs.find(t => t.dataset.tab === p.dataset.pane);
          if (matchTab) select(matchTab, false);
        });
      });
    });

    document.querySelectorAll('[data-dl-csv]').forEach(btn => {
      btn.addEventListener('click', () => {
        const key = btn.dataset.dlCsv;
        const fn = SKY.csvBuilders[key];
        if (fn) {
          const { filename, headers, rows } = fn();
          SKY.downloadCSV(filename, headers, rows);
        }
      });
    });
    document.querySelectorAll('[data-dl-svg]').forEach(btn => {
      btn.addEventListener('click', () => SKY.downloadSVG(btn.dataset.dlSvg, btn.dataset.dlName));
    });
    document.querySelectorAll('[data-copy-embed]').forEach(btn => {
      btn.addEventListener('click', () => SKY.copyEmbed(btn.dataset.copyEmbed));
    });
  }

  /* ---------- Embed Mode (?embed=blood|biophysics|eeg|pharma|meta) ---------- */
  function applyEmbedMode() {
    const embed = new URLSearchParams(window.location.search).get('embed');
    if (!embed) return;
    const sec = document.querySelector(`section[data-embed-id="${CSS.escape(embed)}"]`);
    if (sec) {
      document.body.classList.add('embed-mode');
      sec.classList.add('embed-target');
    }
  }

  /* ---------- Native <dialog> Lightbox (modern-web-guidance) ---------- */
  function wireLightbox() {
    const dlg = document.getElementById('fig-dialog');
    const img = document.getElementById('fig-dialog-img');
    const title = document.getElementById('fig-dialog-title');
    if (!dlg) return;
    document.querySelectorAll('.fig-trigger').forEach(btn => {
      btn.addEventListener('click', () => {
        img.src = btn.dataset.img;
        img.alt = btn.querySelector('img')?.alt || btn.dataset.title;
        title.textContent = btn.dataset.title;
        dlg.showModal();
      });
    });
    if (!('closedBy' in HTMLDialogElement.prototype)) {
      const outside = (e, d) => {
        const r = d.getBoundingClientRect();
        return e.clientX < r.left || e.clientX > r.right || e.clientY < r.top || e.clientY > r.bottom;
      };
      let downOut = false;
      dlg.addEventListener('pointerdown', e => { downOut = outside(e, dlg); });
      dlg.addEventListener('pointerup', e => { if (downOut && outside(e, dlg)) dlg.close(); });
    }
  }

  /* ---------- 21 Anti-Confound Guards Table ---------- */
  function wireGuards() {
    const tbody = document.getElementById('guards-tbody');
    const input = document.getElementById('guard-search');
    const countEl = document.getElementById('guard-count');
    if (!tbody) return;
    let guards = [];
    const render = (q = '') => {
      const ql = q.trim().toLowerCase();
      const rows = guards.filter(g => !ql || g.id.toLowerCase().includes(ql) || g.origin.toLowerCase().includes(ql) || g.rule.toLowerCase().includes(ql));
      countEl.textContent = `${rows.length} / ${guards.length} guards shown`;
      tbody.innerHTML = rows.map(g => `
        <tr>
          <td class="mono" style="white-space:nowrap;color:var(--navy);font-weight:700;">${SKY.esc(g.id)}</td>
          <td>${SKY.esc(g.origin)}</td>
          <td>${SKY.esc(g.rule)}</td>
        </tr>`).join('');
    };
    input.addEventListener('input', () => render(input.value));
    fetch('assets/trust_ledger.json')
      .then(r => r.json())
      .then(d => { guards = d.guards_learned || []; render(); })
      .catch(() => { countEl.textContent = 'Unavailable offline'; });
  }

  SKY.setTable = function (tableId, headers, rows) {
    const tbl = document.getElementById(tableId);
    if (!tbl) return;
    tbl.innerHTML = `<thead><tr>${headers.map(h => `<th>${SKY.esc(h)}</th>`).join('')}</tr></thead>`
      + `<tbody>${rows.map(r => `<tr>${r.map((c, idx) => `<td${idx > 0 ? ' class="num"' : ''}>${SKY.esc(c)}</td>`).join('')}</tr>`).join('')}</tbody>`;
  };

  applyEmbedMode();
  wireCardTabs();
  wireLightbox();
  wireGuards();
})();
