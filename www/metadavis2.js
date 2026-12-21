(function () {
  function register() {
    Shiny.addCustomMessageHandler('md_bulk_progress', function (message) {
      var bar = document.getElementById('md_bulk_bar');
      var status = document.getElementById('md_bulk_status');
      if (bar) {
        var percent = Math.max(0, Math.min(100, Math.round(message.percent || 0)));
        bar.style.width = percent + '%';
        bar.textContent = percent + '%';
        bar.setAttribute('aria-valuenow', percent);
        bar.className = 'progress-bar ' + (message.state === 'Completed' ? 'progress-bar-success' : message.state === 'Failed' ? 'progress-bar-danger' : 'progress-bar-info progress-bar-striped active');
      }
      if (status) status.textContent = message.text;
    });
    Shiny.addCustomMessageHandler('md_download_ready', function (message) {
      window.setTimeout(function () {
        var link = document.getElementById(message.id);
        if (link && link.getAttribute('href') && !link.classList.contains('disabled')) link.click();
      }, 200);
    });
  }
  if (window.Shiny && Shiny.addCustomMessageHandler) register();
  else $(document).one('shiny:connected', register);
  function collapseState(box) {
    var collapsed = box.classList.contains('collapsed-box');
    $(box).find('> .box-header [data-widget="collapse"]').attr('aria-expanded', !collapsed)
      .attr('title', collapsed ? 'Show box' : 'Hide box').find('i')
      .toggleClass('fa-plus', collapsed).toggleClass('fa-minus', !collapsed);
  }
  $(document).on('collapsed.boxwidget expanded.boxwidget', '.box', function () { collapseState(this); });
  $(function () { $('.box').each(function () { collapseState(this); }); });
})();
