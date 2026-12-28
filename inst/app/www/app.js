// Copy the text of an element (R code, the R script) to the clipboard
function copyText(id, btn) {
  var el = document.getElementById(id);
  if (!el) return;
  var text = el.innerText;
  var done = function () {
    if (!btn) return;
    var old = btn.innerHTML;
    btn.innerHTML = 'Copied';
    setTimeout(function () { btn.innerHTML = old; }, 1500);
  };
  if (navigator.clipboard && window.isSecureContext) {
    navigator.clipboard.writeText(text).then(done);
  } else {
    var ta = document.createElement('textarea');
    ta.value = text;
    document.body.appendChild(ta);
    ta.select();
    try { document.execCommand('copy'); done(); } finally { document.body.removeChild(ta); }
  }
}

// Column pickers that cannot share a column (an analysis' "excl" pickers, defined in
// <script class="excl-def"> blocks): a column chosen in one is greyed out in the others,
// and a button on a chosen column moves it to its partner picker ("swap").
(function () {
  var defs = null;
  function getDefs() {
    // read once the page holds them (the observer starts before the body is parsed)
    if (!defs || !defs.length) defs = Array.prototype.map.call(document.querySelectorAll('script.excl-def'),
                                               function (el) { return JSON.parse(el.textContent); });
    return defs;
  }
  function sel(id) { var el = document.getElementById(id); return el && el.selectize; }
  function vals(s) { var v = s.getValue(); return v ? [].concat(v) : []; }
  // grey out, in picker `id`, the columns the other pickers of its group hold
  function grey(def, id) {
    var s = sel(id);
    if (!s) return;
    var taken = {};
    def.ids.forEach(function (o) { if (o !== id && sel(o)) vals(sel(o)).forEach(function (v) { taken[v] = true; }); });
    Object.keys(s.options).forEach(function (v) {
      var opt = s.options[v], dis = !!taken[v];
      if (!!opt.disabled !== dis) s.updateOption(v, Object.assign({}, opt, { disabled: dis }));
    });
  }
  function wire() {
    getDefs().forEach(function (def) {
      def.ids.forEach(function (id) {
        var s = sel(id);
        if (!s || s.__excl) return;
        s.__excl = true;
        s.on('dropdown_open', function () { grey(def, id); });
      });
    });
    decorate();
  }
  // the move buttons on the chosen columns of the pickers that have a partner
  function decorate() {
    getDefs().forEach(function (def) {
      Object.keys(def.swap || {}).forEach(function (from) {
        var s = sel(from), to = def.swap[from];
        if (!s) return;
        s.$control.find('.item').each(function () {
          var t = sel(to);
          if (this.querySelector('.swap-btn') || !t || !t.options[this.getAttribute('data-value')]) return;
          var b = document.createElement('span');
          b.className = 'swap-btn';
          b.setAttribute('role', 'button');
          b.setAttribute('tabindex', '-1');
          b.title = 'Move to ' + (def.labels[to] || 'the other list');
          b.setAttribute('aria-label', b.title);
          b.dataset.from = from; b.dataset.to = to; b.dataset.value = this.getAttribute('data-value');
          b.innerHTML = '&#8644;';
          this.insertBefore(b, this.querySelector('.remove'));
        });
      });
    });
  }
  document.addEventListener('mousedown', function (e) {
    var b = e.target.closest && e.target.closest('.swap-btn');
    if (!b) return;
    e.preventDefault(); e.stopPropagation();
    var from = sel(b.dataset.from), to = sel(b.dataset.to), v = b.dataset.value;
    if (!from || !to || !to.options[v]) return;   // the partner does not list this column
    from.removeItem(v);
    to.updateOption(v, Object.assign({}, to.options[v], { disabled: false }));
    if (to.settings.maxItems === 1) to.setValue(v); else to.addItem(v);
  }, true);
  // simplified: one observer on the whole page re-wires after any change (at most once per
  // frame); cheap for a few dozen pickers. With many more, observe the sidebars only.
  var queued = false;
  new MutationObserver(function () {
    if (queued) return;
    queued = true;
    requestAnimationFrame(function () { queued = false; wire(); });
  }).observe(document.documentElement, { childList: true, subtree: true });
})();
