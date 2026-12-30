# Finding a planet by the dimming of its star

*By Renato Moura Cavalcanti da Silva · An amateur study · December 29, 2026 · [Code and data](README.md)*

> **Please read this first.** This is a learning project, not peer-reviewed research. The planet is not new: it was announced in 2008. The study was developed with an AI assistant (Claude, by Anthropic), which wrote the code, ran the calculations and drafted the text at my request.

In ten days of measurements by NASA's Kepler telescope, a star dimmed five times, always at the same pace. The object that covers it is one and a half times as wide as Jupiter, and its mass confirms that it is a planet. The measurements in this study agree with the published ones.

## Contents

- [Understanding the study](#understanding-the-study) (no equations)
- [Result](#result)
- [1. Why the star dims](#1-why-the-star-dims)
- [2. Calculations by hand](#2-calculations-by-hand)
- [3. The real data](#3-the-real-data)
- [4. The blind search and the measurement](#4-the-blind-search-and-the-measurement)
- [5. Is it really a planet?](#5-is-it-really-a-planet)
- [6. What this method cannot see](#6-what-this-method-cannot-see)
- [7. The program](#7-the-program)
- [8. Conclusion](#8-conclusion)
- [References](#references)

## Understanding the study

This section explains the whole work without equations. The calculations and the data come in the sections that follow.

### What it is about

Planets around other stars are almost impossible to see. They are small, dark, and sit right next to something thousands of times brighter. It is like looking for a fly beside a lighthouse, from kilometers away.

But the fly gives itself away when it passes **in front** of the lighthouse, because the light drops a little. This passage is called a **transit**. By measuring the brightness of a star all the time, we can find planets without ever seeing them.

This study does that with real NASA data. The star is called HAT-P-7 and is about 1,090 light-years away, in the constellation Cygnus.

### The idea

Each detail of the dip in brightness tells us something about the planet:

- **How much the light drops** shows the size. A bigger planet blocks more light.
- **How often it drops** shows the length of the planet's year.
- **How long the drop lasts** shows where the planet crosses the star and how far away it orbits.

The drawing below is to scale. At the top, the planet crosses the star. At the bottom, the brightness measured by Kepler at the same moment.

![The planet crossing the star, to scale, with the brightness measured by Kepler underneath](figures/transit_to_scale.png)

The bottom of the dip is round because the edge of the star is darker than its center. When the planet covers the center, more light is lost.

### The method

1. **Clean the data.** Measurements that NASA itself flagged as bad are removed.
2. **Search blindly.** The program does not know that a planet exists. It tries 6,000 different periods and checks which one lines up the dips.
3. **Measure the dip.** A model of a dark disk over a bright disk is adjusted until it imitates the curve.
4. **Be suspicious.** Two stars eclipsing each other can imitate a planet. The program looks for the signs that give them away.
5. **Weigh it.** The planet pulls the star back and forth. Measurements of this swing, made in Hawaii, give the mass.
6. **Test the limits.** Fake planets are hidden in the real data, to see which ones the method would miss.

### The results

**The planet shows up without help.** Every 2.2 days, the star becomes 0.67% darker for almost 4 hours. It is like switching off one lamp in a panel of 150.

**It is a very hot giant.** It is one and a half times as wide as Jupiter, and ten times closer to its star than Mercury is to the Sun. Its temperature is above 2,200 kelvins (about 1,960 °C), enough to melt iron.

**The scale confirms that it is a planet.** Its mass is 1.84 times that of Jupiter, far below the limit of 13 beyond which the object would no longer be called a planet.

**The discovery is not new.** This planet was announced in 2008 by another team. The study finds it again with public data and checks whether the numbers agree. They do.

### Words used below

| Term | In plain words |
| --- | --- |
| Transit | the passage of the planet in front of the star |
| Period | the time of one full orbit; the planet's "year" |
| Light curve | the chart of the star's brightness over time |
| ppm | parts per million; 100 ppm is 0.01% |
| Radius | half of the diameter |
| Astronomical unit (AU) | the distance from the Earth to the Sun, about 150 million km |
| Radial velocity | how fast the star moves towards us or away from us |
| Correlated noise | neighboring errors that resemble each other and mislead the statistics |

## Result

The measurements in this study, made with ten days of data, agree with those published by teams that used years of observations:

| Quantity | This study | Published value | Source of the published value |
| --- | --- | --- | --- |
| Orbital period (days) | 2.20479 ± 0.00005 | 2.204735 | TEPCat [7] |
| Planet radius / star radius | 0.0776 ± 0.0003 | 0.07759 ± 0.00003 | Morris et al. [5] |
| Distance / star radius | 4.16 ± 0.05 | 4.150 ± 0.004 | Morris et al. [5] |
| Inclination of the orbit (degrees) | 83.3 ± 0.4 | 83.11 ± 0.03 | Morris et al. [5] |
| Duration of the transit (hours) | 3.953 ± 0.008 | 3.943 | TEPCat [7] |
| Planet radius (Jupiter = 1) | 1.50 ± 0.01 | 1.51 | NASA [8] |
| Planet mass (Jupiter = 1) | 1.84 ± 0.04 | 1.84 | NASA [8] |
| Density (g/cm³) | 0.67 ± 0.03 | 0.66 ± 0.01 | TEPCat [7] |

The period is off by less than 5 seconds. The density is lower than that of water, which is 1: the planet is a ball of gas swollen by heat.

The radius and the mass in units of Jupiter depend on the size and the mass of the star, which were not measured here. They come from Christensen-Dalsgaard et al. [4], who used the vibrations of the star seen by Kepler itself.

## 1. Why the star dims

The dip in brightness is a ratio between two areas: the disk of the planet and the disk of the star.

**The size.** Seen from here, both are circles. The area of a circle is π times the radius squared, and the π cancels out in the division. Call *k* the radius of the planet divided by the radius of the star:

```math
\mathrm{dip} \approx \frac{\pi R_p^2}{\pi R_\star^2} = \left(\frac{R_p}{R_\star}\right)^2 = k^2
```

This is the most important calculation in the study. It also shows a limit: the transit measures the size of the planet **relative to the star**. An error in the size of the star becomes an error in the size of the planet.

**The distance.** Kepler's third law links the period *P* to the distance *a* between planet and star. *M* is the mass of the star and *G* is the gravitational constant:

```math
a^3 = \frac{G M P^2}{4\pi^2}
```

**The path.** The planet may cross the star through the middle or near the edge. The number *b* measures this: 0 is the center and 1 is the edge. With φ marking the position along the orbit, the distance *z* between the centers of the two disks, in star radii, is:

```math
z = \sqrt{\left(\frac{a}{R_\star}\right)^2 \sin^2\varphi + b^2\cos^2\varphi}, \qquad \varphi = \frac{2\pi (t - t_0)}{P}
```

When *z* is greater than 1 + *k*, the disks do not touch and the brightness is normal. When it is less than 1 − *k*, the whole planet is in front of the star.

**The dark edge.** The disk of a star is not equally bright everywhere. At the edge we see higher and cooler layers, which shine less. The brightness of a point depends on μ, which is 1 at the center and 0 at the edge:

```math
I(\mu) = 1 - u_1(1-\mu) - u_2(1-\mu)^2
```

The program adds up the brightness of all the points covered by the planet. The result is the rounded curve in the drawing to scale. The numbers *u*₁ and *u*₂ are not assumed: they come from the data.

**The mass.** The planet and the star revolve around a common point. The star, being heavier, makes a small circle. Its swing, *K*, reveals the mass of the planet, *m*. The angle *i* is the inclination of the orbit:

```math
K = \left(\frac{2\pi G}{P}\right)^{1/3} \frac{m\,\sin i}{(M+m)^{2/3}}
```

## 2. Calculations by hand

Five calculations redo the study without the program. All you need is a scientific calculator.

**Calculation 1: the period.** The middle of the first dip comes 0.830 days after the start of the measurements. The middle of the fifth comes 9.649 days after. There are four orbits between them:

1. 9.649 − 0.830 = 8.819 days.
2. 8.819 ÷ 4 = **2.205 days**.

**Calculation 2: the size.** In the middle of the dip, the star loses 0.672% of its brightness, or 0.00672. The star has 1.991 times the radius of the Sun, or 1,385,000 km:

1. √0.00672 = 0.0820.
2. 0.0820 × 1,385,000 = 113,500 km, or 1.59 times the radius of Jupiter (71,492 km).

The program gives 1.50. The simple calculation is 6% too high because the planet covers a region brighter than the average of the star. The program corrects this with the dark edge of section 1.

**Calculation 3: the distance.** In years, astronomical units and masses of the Sun, Kepler's law becomes simple: *a*³ = *M* × *P*². The star has 1.52 times the mass of the Sun:

1. *P* = 2.2048 ÷ 365.25 = 0.006036 years.
2. *a*³ = 1.52 × 0.006036² = 0.00005539.
3. *a* = **0.0381 astronomical units**, or 5.7 million km. Mercury is at 0.387.

**Calculation 4: the temperature.** A planet that absorbs all the light and spreads the heat well has a temperature that depends only on the star, at 6,440 kelvins, and on the distance. The orbit is 4.16 star radii wide:

```math
T = T_\star\sqrt{\frac{R_\star}{2a}} = 6440\times\sqrt{\frac{1}{2\times 4.16}} = 2233\ \mathrm{K}
```

**Calculation 5: the mass.** Jupiter would make the Sun swing at 28.43 m/s if it were one astronomical unit away, with an orbit of one year. We only need to correct for the mass of this star and for this period:

1. Mass correction: 1.52 to the power −2/3 = 0.756.
2. Period correction: 0.006036 to the power −1/3 = 5.492.
3. A Jupiter there would cause 28.43 × 0.756 × 5.492 = 118 m/s.
4. The star swings at 215.7 m/s. So 215.7 ÷ 118 = **1.83 Jupiters**. With the slight tilt of the orbit, 1.84.

## 3. The real data

All the data are public. The main one is a NASA file with one brightness measurement per minute, during 9.7 days of May 2009.

| Data | Origin | What it provides |
| --- | --- | --- |
| Brightness of the star KIC 10666592 | Kepler space telescope, NASA [1] | 14,280 measurements, of which 13,203 are good |
| Distance of the star | Gaia satellite, ESA, release DR3 [9] | parallax of 2.9991 ± 0.0114 thousandths of an arcsecond |
| Speed of the star | Keck telescope, Hawaii, in Pál et al. [2] | 8 measurements |
| Mass and radius of the star | vibrations of the star [4] | 1.520 masses and 1.991 radii of the Sun |

These ten days have a history. They were the first sample from Kepler, collected during its testing phase, and led to a paper in Science in 2009 [3].

**Where the file comes from.** The program uses the [copy kept by the Astropy project](https://github.com/astropy/astropy-data) on GitHub. The original is in NASA's MAST archive, which could not be reached during this study. So the copy was not compared byte by byte with the original.

**A cross-check with ESA.** Gaia lets us work out the size of the star in another way, without Kepler:

1. The distance is 1000 ÷ 2.9991 = 333 parsecs, or 1,088 light-years.
2. The star has magnitude 10.46 seen from here. At that distance, it gives off 5.7 times the light of the Sun.
3. With a temperature of 6,440 kelvins against 5,772 for the Sun, the radius is √5.7 × (5772 ÷ 6440)² = **1.92 radii of the Sun**.

The value used in the study is 1.99. A difference of 3% is small for a calculation that ignores the dust between us and the star.

## 4. The blind search and the measurement

**What the data show.** The five dips are visible to the naked eye in the chart. The small ups and downs at the top are variations of the instrument and of the star itself.

![Brightness of the star during ten days, with five dips of 0.67% every 2.2 days](figures/ten_days.png)

**The search.** A human eye could not keep up with the more than 100,000 stars that Kepler watched, so the program searches by itself. It cuts the ten days into pieces of equal length and stacks them. If the length is right, the dips fall on top of each other and the signal grows.

The highest peak is at 2.2 days, with a strength of 726. Pure chance rarely goes above 13. The other peaks are echoes of the same planet: at half or double the period, some of the dips also line up.

![Strength of the signal at each trial period, with the highest peak at 2.2 days](figures/blind_search.png)

**The measurement.** The model of section 1 was fitted to the four complete transits, with 3,282 measurements. The differences between data and model are around 0.005%, with no pattern that would point to a wrong shape.

![Curve of the transit with the best fit, and the differences between data and model](figures/transit_fit.png)

**Is the program right?** Three independent checks say yes:

| Check | Result |
| --- | --- |
| Transit curve against the batman package, used by astronomers | largest difference of 0.01 ppm |
| Blind search against the one in the Astropy project | 2.208 days here and 2.207 there |
| Final values against the published ones | all agree (table in "Result") |

**The margins of error.** Each one-minute measurement wobbles by 166 ppm. Besides, neighboring errors resemble each other, and treating them as independent would give a false precision. The program measured this effect and enlarged all the margins 1.7 times.

## 5. Is it really a planet?

The dip in brightness alone does not prove it. A small red dwarf is almost the size of Jupiter and would cast the same shadow. Four tests tell the cases apart.

**Test 1: are the dips equal?** Two stars eclipsing each other usually alternate a deep dip and a shallow one. Here, the ratio of the radii measured in each dip was 0.0774, 0.0776, 0.0778 and 0.0774. The largest difference is 0.6%.

**Test 2: does the fifth dip arrive on time?** The data end in the middle of the fifth transit, so it was left out of the fit. The model had to predict it. It came 0.2 minutes before the predicted time, with a margin of 0.3 minutes.

**Test 3: does the object shine like a star?** Half an orbit after the transit, it passes **behind** the star and its light disappears. If it were another star, the loss would be large. It was only 117 ± 10 ppm, or 1 part in 8,500. This is the light of a glowing planet.

![A drop of 117 parts per million when the planet passes behind the star](figures/hidden_planet.png)

**Test 4: how much does it weigh?** This is the decisive test. The eight Keck measurements show the star moving back and forth at 216 ± 4 m/s, at the same pace as the dips. The swing corresponds to **1.84 ± 0.04 Jupiter masses**. A star would have more than 75 Jupiter masses, and above 13 the object would already be a brown dwarf.

![Speed of the star along the orbit, with the eight Keck measurements](figures/weighing.png)

The Keck measurements are from 2007, almost two years before those of Kepler. Even so, the clock taken from the dips gets the position of the planet right at that time.

**A warning about test 3.** The Science paper that used these same ten days found 130 ± 11 ppm [3], close to the value here. With 355 eclipses instead of 4, the value fell to 69 ± 4 ppm [5]. In other words, the margin of ± 10 was too optimistic. With little data, a weak signal can mislead even professionals.

## 6. What this method cannot see

With these ten days, a planet the size of the Earth would go unnoticed. To find this out, the program erased the real planet, hid 1,120 fake planets in the same data and counted how many the search found again.

Each square shows the percentage of planets found. The darker, the better:

![Percentage of fake planets found again, by size and orbital period](figures/limits.png)

- **Four Earths or more:** almost all of them show up. That is the size of Neptune.
- **Between two and three Earths:** it depends on luck and on how many orbits fit in the ten days.
- **One Earth:** none of the 160 was found. Its shadow takes 21 ppm of the light of this star, well below what ten days allow us to see.

A real Earth would be even harder, because it takes a year to complete an orbit. The star would have to be watched for several years to see the shadow repeat. That is why Kepler spent four years looking at the same patch of sky.

**Other limits of the study:**

- **The star was not measured here.** An error in its radius goes straight into the radius of the planet.
- **The orbit was treated as circular.** Published measurements show that it is almost perfectly round.
- **The speeds scatter a little more than expected.** The program added 7.7 m/s to the margin of each one to compensate.
- **The alarm level belongs to this data set.** Another star, calmer or more active, would have another limit.

## 7. The program

The results above were produced by [`find_planet.py`](find_planet.py), and the charts by [`make_figures.py`](make_figures.py). The [README](README.md) explains how to run them.

The calculations of section 2 give the approximate answer. The computer tries 6,000 periods, adds up the brightness of each point covered by the planet, and repeats the fit more than 60,000 times to find the margin of error.

## 8. Conclusion

**We found a planet that nobody can see, using only its shadow.** Ten days of light were enough to measure its size, the length of its year, its distance and its temperature. A second measurement, the swing of the star, confirmed that it is a planet.

### The shadow on the curtain

Imagine a curtain lit from behind, with a shadow that passes always at the same pace. From the shadow, you know how big the passer-by is and how often they come back. But you do not know whether it is a person or a cardboard cutout.

It is the same with the planet. The dip in brightness shows the shadow. Only the scale tells what it is made of. That is why a candidate found by its light only becomes a confirmed planet after other tests.

### Questions anyone would ask

| Question | Answer |
| --- | --- |
| What is this planet like? | A ball of gas, one and a half times as wide as Jupiter and less dense than water. |
| How long is a year there? | 2.2 days. Someone who is 40 on Earth would be more than 6,600 years old there. |
| Could we live on it? | No. There is no solid ground, and the heat melts iron. |
| Did we discover it? | No. It was announced in 2008. We found it again and checked the numbers. |
| Could we find an Earth this way? | Not with ten days of data. The test in section 6 shows that it would go unnoticed. |
| Does every planet show up like this? | No. The orbit has to be edge-on to us. Here the chance was 1 in 4. For the Earth seen from afar, it would be 1 in 215. |

### What the study teaches

- **A simple signal can yield a lot.** From a dip of 0.67% come the size, the orbit and the temperature of a world more than a thousand light-years away.
- **Being suspicious is part of the job.** Half of the work was trying to prove that it was not a planet.
- **Little data can mislead.** The planet's own light came out too strong here and in the original paper as well. Only years of measurements corrected the value.
- **Not finding is not the same as not being there.** A small planet, or one with a tilted orbit, would be there without this method seeing it.

This simple method has found more planets than any other: 4,833 of the 6,488 confirmed ones, three out of four, according to NASA's Exoplanet Archive [10].

**To tell someone in one minute:** when a planet passes in front of its star, the star dims a little. With public NASA data, we saw a star dim every 2.2 days. From the size of the dip, the object is bigger than Jupiter. From the swing it causes in the star, we know how much it weighs. And from its weight, we know that it is a planet.

## References

1. NASA Kepler mission. Light curve of KIC 10666592, quarter 0, short cadence, data release 25. Copy kept by [astropy/astropy-data](https://github.com/astropy/astropy-data).
2. Pál, A. et al. (2008). *HAT-P-7b: An Extremely Hot Massive Planet Transiting a Bright Star in the Kepler Field*. The Astrophysical Journal 680, 1450. [arXiv:0803.0746](https://arxiv.org/abs/0803.0746)
3. Borucki, W. J. et al. (2009). *Kepler's Optical Phase Curve of the Exoplanet HAT-P-7b*. Science 325, 709. [Zenodo](https://zenodo.org/record/1230908)
4. Christensen-Dalsgaard, J. et al. (2010). *Asteroseismic Investigation of Known Planet Hosts in the Kepler Field*. The Astrophysical Journal Letters 713, L164. [arXiv:1001.0032](https://arxiv.org/abs/1001.0032). The mass and radius were read in Narita et al. (2010), [arXiv:1004.2458](https://arxiv.org/abs/1004.2458), who quote them.
5. Morris, B. M. et al. (2013). *Kepler's Optical Secondary Eclipse of HAT-P-7b and Probable Detection of Planet-Induced Stellar Gravity Darkening*. The Astrophysical Journal Letters 764, L22. [arXiv:1301.4503](https://arxiv.org/abs/1301.4503)
6. Kreidberg, L. (2015). *batman: BAsic Transit Model cAlculatioN in Python*. [arXiv:1507.08285](https://arxiv.org/abs/1507.08285)
7. Southworth, J. *TEPCat*, [page of HAT-P-7](https://astro.keele.ac.uk/jkt/tepcat/planets/HAT-P-07.html).
8. NASA Exoplanet Catalog, [HAT-P-7 b](https://science.nasa.gov/exoplanet-catalog/hat-p-7-b/).
9. Gaia Collaboration (2023). *Gaia Data Release 3. Summary of the content and survey properties*. [arXiv:2208.00211](https://arxiv.org/abs/2208.00211). The parallax was read on the [Wikipedia page of the star](https://en.wikipedia.org/wiki/HAT-P-7), because the ESA archive could not be reached.
10. NASA Exoplanet Archive, [exoplanet counts](https://exoplanetarchive.ipac.caltech.edu/docs/counts_detail.html), read in December 2026.
