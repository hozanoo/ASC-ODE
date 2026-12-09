# ASC-ODE

A package for solving ordinary differential equations.

## Team 04 – Project Submission

Numerical Simulation and Scientific Computing I (360.242)  
TU Wien – Winter Semester 2026/27

- Youssef Hosan 
- Ferreira Rambo Nicolas 
- Guryca Simon

## Documentation

- [Team 04 – Online Documentation](https://hozanoo.github.io/ASC-ODE/)
- [Original ASC-ODE Documentation](https://tuwien-asc.github.io/ASC-ODE/)
- [Theory and Lecture Notes](https://jschoeberl.github.io/IntroSC/ODEs/ODEs.html)

The documentation in `docs/` is a [Jupyter Book](https://jupyterbook.org) (version 2).

To preview it locally:

```bash
npm install -g jupyter-book
cd docs
jupyter-book start
```

On every push to `main`, the GitHub workflow
`.github/workflows/docs.yml` builds the documentation
and publishes it on GitHub Pages.
