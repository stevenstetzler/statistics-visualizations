# statistics-visualizations

Interactive statistics visualizations. The pages live in `dof/`: `tutorial.html` (step by step) and `index.html` (full explorer), linked from the top-level `index.html`.

Rebuild with `npm install && npm run build` (sources in `src/`, output in `dof/`).

`center_and_spread/` is a hand-written, build-free page (`index.html`, `style.css`, `app.js`, `stats.js`) on estimating the center and spread of a contaminated sample. It borrows the KaTeX files vendored in `dof/vendor/katex`.

`orbit_uncertainty/` is a build-free page comparing STM covariance mapping, sigma points (unscented transform) and Monte Carlo for real asteroid orbit solutions. `orbit.js` is the n-body integrator, variational equations and unscented transform (also usable from Node); `worker.js` runs it off the main thread. Inputs in `data/` come from the JPL SBDB and Horizons APIs via `python3 tools/fetch_data.py`; `node tools/check.mjs` compares the propagated 1σ uncertainties with Horizons. Serve the repository over HTTP (module workers do not load from `file://`).
