# Finding a planet by the dimming of its star

A learning project in astronomy. It takes ten days of real measurements by NASA's Kepler telescope, searches them blindly for a planet, measures it, weighs it, and tests what the method would miss.

![The planet crossing the star, to scale, with the brightness measured by Kepler underneath](figures/transit_to_scale.png)

**The answer: it is a planet, 1.5 times as wide as Jupiter, with a year of 2.2 days.** The program finds it without being told where to look, and every measurement agrees with the published ones. The planet, HAT-P-7 b, has been known since 2008.

**[Read the full study](STUDY.md)** ([PDF](study.pdf), [PDF in Portuguese](Achar%20um%20planeta%20pela%20queda%20de%20brilho%20da%20estrela.pdf)). It starts with a section without equations.

## Before you rely on this

- **This is an amateur study** by Renato Moura Cavalcanti da Silva, not peer-reviewed research.
- **The planet is not new.** It was announced by [Pál et al. (2008)](https://arxiv.org/abs/0803.0746).
- **It was developed with an AI assistant** (Claude, by Anthropic), which wrote the code, ran the calculations and drafted the text at my request. I use it to learn.
- **Corrections are welcome.** If you find a mistake, please open an issue.

## Results

| Quantity | This study | Published |
| --- | --- | --- |
| Orbital period (days) | 2.20479 ± 0.00005 | 2.204735 |
| Planet radius / star radius | 0.0776 ± 0.0003 | 0.07759 ± 0.00003 |
| Planet radius (Jupiter = 1) | 1.50 ± 0.01 | 1.51 |
| Planet mass (Jupiter = 1) | 1.84 ± 0.04 | 1.84 |

The sources are in the [study](STUDY.md#result).

## What is here

| File | What it is |
| --- | --- |
| [`STUDY.md`](STUDY.md), [`study.pdf`](study.pdf) | the full study: theory, calculations, data, results and conclusion |
| [`find_planet.py`](find_planet.py) | downloads the data, finds the planet, measures it, weighs it and tests the limits |
| [`make_figures.py`](make_figures.py) | draws all the charts, in English or Portuguese |
| [`results/`](results) | the numbers behind the charts |
| [`figures/`](figures) | the charts |

## How to run it

You need Python 3.10 or newer.

```
pip install -r requirements.txt
python find_planet.py
python make_figures.py
```

The first run downloads one file of 1.5 MB into a folder called `data`.

| Command | What it does | Time on 2 cores |
| --- | --- | --- |
| `python find_planet.py --quick` | blind search only | a few seconds |
| `python find_planet.py` | search, measurement, tests and weighing | 2 minutes |
| `python find_planet.py --limits` | hides fake planets in the data | 15 minutes |
| `python make_figures.py` | draws the charts (add `--lang pt` for Portuguese) | under 1 minute |

## Data and credits

The data belong to the teams that measured them. If you use them, cite the original papers.

| Data | Where it comes from | Paper |
| --- | --- | --- |
| Brightness of the star | NASA Kepler, copy kept by [astropy/astropy-data](https://github.com/astropy/astropy-data) | [Borucki et al. (2009)](https://zenodo.org/record/1230908) |
| Speed of the star | Keck telescope, 8 values written in the program | [Pál et al. (2008)](https://arxiv.org/abs/0803.0746) |
| Mass and radius of the star | vibrations of the star seen by Kepler | [Christensen-Dalsgaard et al. (2010)](https://arxiv.org/abs/1001.0032) |
| Distance of the star | Gaia DR3, ESA | [Gaia Collaboration (2023)](https://arxiv.org/abs/2208.00211) |

The transit model was checked against [batman](https://github.com/lkreidberg/batman), and the blind search against [Astropy](https://www.astropy.org).

## License

The code is under the [MIT License](LICENSE). The text and figures are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
