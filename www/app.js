/* ArabidopsisBLAST · 前端小交互（对应 PoplarBLAST v1.1 的快捷键、导入、复制） */
(function () {
  function $(id) { return document.getElementById(id); }

  // 查询框输入：确保实时刷新计数与提示
  document.addEventListener('input', function (e) {
    if (e.target && e.target.id === 'query' && window.Shiny) {
      Shiny.setInputValue('query', e.target.value, { priority: 'event' });
    }
  });

  // 导入查询文件（纯浏览器读取，不联网）
  document.addEventListener('click', function (e) {
    if (e.target.closest && e.target.closest('#fileBtn')) {
      var f = $('qfile'); if (f) { f.value = ''; f.click(); }
    }
  });
  document.addEventListener('change', function (e) {
    if (e.target && e.target.id === 'qfile' && e.target.files && e.target.files[0]) {
      var file = e.target.files[0];
      if (file.size > 3 * 1024 * 1024) { alert('请导入 3 MB 以内的查询文本，大型参考文件请用「添加库」。'); return; }
      var reader = new FileReader();
      reader.onload = function () {
        var ta = $('query'); if (!ta) return;
        ta.value = String(reader.result || '');
        ta.dispatchEvent(new Event('input', { bubbles: true }));
        if (window.Shiny) Shiny.setInputValue('query', ta.value, { priority: 'event' });
      };
      reader.readAsText(file, 'utf-8');
    }
  });

  // 复制（逐位比对 / FASTA）
  window.copyEl = function (id) {
    var el = $(id); if (!el) return;
    var text = ('value' in el && el.tagName !== 'PRE') ? el.value : el.innerText;
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(function () {
        if (window.Shiny) Shiny.setInputValue('copied', { nonce: Date.now() });
      }, function () { fallbackCopy(text); });
    } else fallbackCopy(text);
  };
  function fallbackCopy(text) {
    var ta = document.createElement('textarea'); ta.value = text; document.body.appendChild(ta);
    ta.select(); try { document.execCommand('copy'); } catch (e) {}
    document.body.removeChild(ta);
    if (window.Shiny) Shiny.setInputValue('copied', { nonce: Date.now() });
  }

  // 键盘快捷键：Ctrl+Enter 开始比对；Ctrl+O 导入文件；F1 使用说明
  document.addEventListener('keydown', function (e) {
    if (document.querySelector('.modal-backdrop')) return;
    if (e.ctrlKey && e.key === 'Enter') {
      e.preventDefault();
      var run = $('run'); if (run && !run.disabled) run.click();
    } else if (e.ctrlKey && (e.key === 'o' || e.key === 'O')) {
      e.preventDefault();
      var fb = $('fileBtn'); if (fb) fb.click();
    } else if (e.key === 'F1') {
      e.preventDefault();
      var hb = $('open_help'); if (hb) hb.click();
    }
  });

  // 行键盘操作（Enter/空格打开详情）
  document.addEventListener('keydown', function (e) {
    var tr = e.target && e.target.closest ? e.target.closest('#rows tr[data-row]') : null;
    if (tr && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); tr.click(); }
  });

  // Toast 自动消失
  document.addEventListener('DOMContentLoaded', function () {
    var mo = new MutationObserver(function () {
      var t = $('toast');
      if (t) { clearTimeout(t._timer); t._timer = setTimeout(function () { t.style.display = 'none'; }, 2600); }
    });
    mo.observe(document.body, { childList: true, subtree: true });
  });
})();