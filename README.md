# Single-dish radio spectroscopy

Can a switched observation recover a narrow emission line on a sloping baseline? In this controlled example the recovered area is **9.25 Jy km s⁻¹**. A 5% uncertainty in the absolute flux scale contributes 0.46 Jy km s⁻¹, over seven times the statistical error of 0.063 Jy km s⁻¹.

![Simulated water line with a Gaussian fit and residuals expressed in units of the estimated noise.](figures/line.png)

## From an observing exercise to a controlled test

During the 2024 Sapienza astrophysics laboratory I visited the Effelsberg 100 m telescope. Our group report covered NGC 7027 as a calibrator, observations of W3(OH) and separate interferometric analyses with CASA and CARTA. [The project page](https://ashurawho.github.io/projects/radio-astronomy/) describes that work.

Here I have reconstructed the single-dish method with **synthetic ON and OFF counts**. The source parameters, noise and gain are prescribed. The results below are a recovery experiment and carry no observational claim about W3(OH). The joint report and telescope files are excluded.

## Reduction

1. Subtract the OFF spectrum from the ON spectrum. Multiply by a constant gain of 6 Jy divided by 1.2 counts. This assumes a stable, linear response and equal background contributions.
2. Use the radio Doppler convention $v=c(\nu_0-\nu)/\nu_0$ with $\nu_0=22.23508$ GHz and $c=299792.458$ km s⁻¹. Higher observed frequencies give negative velocities. No reference-frame correction is applied.
3. Mask −47 to −41 km s⁻¹ and estimate noise from residuals about a straight line in the remaining channels. Divide their residual sum of squares by the number of unmasked channels minus two before taking the square root.
4. Fit a positive Gaussian and a linear baseline jointly to all 361 channels. The window bounds the fitted centre. Propagate the full local covariance of the fit into the integrated area, including the covariance between amplitude and width.

| Parameter | Injected | Recovered | Statistical standard error |
|---|---:|---:|---:|
| Peak flux density (Jy) | 8.000 | 8.016 | 0.051 |
| Centre (km s⁻¹) | −44.300 | −44.306 | 0.0034 |
| Gaussian width σ (km s⁻¹) | 0.460 | 0.460 | 0.0034 |
| Area (Jy km s⁻¹) | 9.224 | 9.250 | 0.063 |

The area $I=A\sigma\sqrt{2\pi}$ integrates the fitted Gaussian over all velocities. The absolute scale multiplies the whole spectrum and is common to all channels. It affects both peak and area. In this idealisation it leaves centre and width unchanged. The shading in the residual panel spans twice the estimated noise on each side.

## Reproduce the analysis

From the repository root, use Python 3.11–3.13 and a virtual environment. The commands below use a POSIX shell.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python reproduce.py
```

The script writes figures to [figures](figures/) and numerical results to [results](results/). It runs offline once the dependencies are installed.

See the [generated spectra](results/synthetic_spectrum.csv), [parameter recovery](results/recovery.csv) and [line-fitting functions](linefit.py). The plotted experiment uses seed 2024. The tests also check 50 independent noise realisations, reversal of the channel axis, the sign convention and invalid calibration factors.

The fit assumes white channel noise and a single isolated Gaussian. The statistical errors condition on the estimated noise. They exclude baseline curvature, blends, finite channel response and velocity-frame uncertainties. A calibrated telescope reduction would also require the relevant observing metadata and time-dependent corrections.

## References

- [Water transition and rest frequency, Table 1](https://www.aanda.org/articles/aa/pdf/2017/06/aa30331-16.pdf).
- [Astropy radio Doppler convention](https://docs.astropy.org/en/stable/api/astropy.units.doppler_radio.html).
- [Effelsberg Observatory](https://www.mpifr-bonn.mpg.de/en/effelsberg).

## Attribution

[Emanuele Anzellotti](https://ashurawho.github.io/) · [ORCID](https://orcid.org/0009-0001-3976-3801) · [Citation metadata](CITATION.cff)

This repository was prepared with AI assistance for code, tests and documentation. Cite the original research and data separately from this implementation.
