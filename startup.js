'use strict';

(async () => {
  const status = document.getElementById('engineStatus');
  try {
    globalThis.Bio = await loadAnalysis();
    startDashboard();
    document.querySelector('header').inert = false;
    document.querySelector('main').inert = false;
    status.remove();
  } catch (error) {
    console.error('GeneCompare startup failed', error);
    status.setAttribute('role','alert');
    status.textContent = 'Python could not start. Reload in a browser with WebAssembly enabled. ' +
      'If you downloaded the site, keep the dist folder alongside index.html.';
  }
})();
