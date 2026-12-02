# GollumFit

GollumFit is an open-source framework for performing binned-likelihood, high-energy neutrino telescope analyses. It fits Monte Carlo simulations to observed data across a large number of nuisance parameters — detector efficiencies, neutrino fluxes, ice properties, and hadronic interactions — using the LBFGSB minimization algorithm.

## Documentation

Full documentation, including installation instructions, code structure, and usage examples, is available at:

**[https://docs.icecube.aq/gollumfit/](https://docs.icecube.aq/gollumfit/main)**

## Performance

The likelihood and its gradient are computed with per-event reduced splines and a closed-form gradient (about 25x faster per evaluation than the dual-number weighter chain). [README_PERFORMANCE.md](README_PERFORMANCE.md) explains the method, how it was validated, and which PhysTools commit it needs.

## Quick Start

See the [installation guide](docs/manual/installation.md) to build from source or run via container, and the [examples](docs/manual/examples.md) for common analysis workflows.

## License

GollumFit is distributed under the BSD license. See [LICENSE](LICENSE) for details.
