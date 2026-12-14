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
