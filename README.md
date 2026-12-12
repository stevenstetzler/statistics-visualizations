# statistics-visualizations

Interactive statistics visualizations. The pages live in `dof/`: `tutorial.html` (step by step) and `index.html` (full explorer), linked from the top-level `index.html`.

Rebuild with `npm install && npm run build` (sources in `src/`, output in `dof/`).

`center_and_spread/` is a hand-written, build-free page (`index.html`, `style.css`, `app.js`, `stats.js`) on estimating the center and spread of a contaminated sample. It borrows the KaTeX files vendored in `dof/vendor/katex`.

`orbit_metrics/` is another build-free page (`index.html`, `style.css`, `app.js`, `metrics.js`): an explainer for Kholshevnikov et al. (2016, MNRAS 462, 2275) on metrics in the space of orbits. It also borrows the KaTeX files from `dof/vendor/katex`.
