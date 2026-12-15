'use strict';

(() => {
  const panel = document.getElementById('plasmid-details-panel');
  const button = document.getElementById('expand-details');

  if (!panel || !button) return;

  function setExpanded(expanded) {
    panel.classList.toggle('details-expanded', expanded);
    document.body.classList.toggle('detail-panel-open', expanded);
    button.setAttribute('aria-expanded', String(expanded));
    button.textContent = expanded
      ? 'Close expanded view'
      : 'Expand details';
  }

  button.addEventListener('click', () => {
    setExpanded(!panel.classList.contains('details-expanded'));
  });

  document.addEventListener('keydown', event => {
    if (
      event.key === 'Escape' &&
      panel.classList.contains('details-expanded')
    ) {
      setExpanded(false);
      button.focus();
    }
  });
})();
