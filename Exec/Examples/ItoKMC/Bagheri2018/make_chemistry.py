#!/usr/bin/env python3
"""Write the transport table and the chemistry files for the Ito-KMC version of the positive-streamer comparison of

  B. Bagheri, J. Teunissen, U. Ebert et al., "Comparison of six simulation codes for positive streamers in air",
  Plasma Sources Sci. Technol. 27 095002 (2018).

The paper prescribes analytic transport coefficients for dry air at 1 bar and 300 K (its section 2.2):

  mu_e  = 2.3987 E^-0.26               (m^2/V/s)
  D_e   = 4.3628e-3 E^0.22             (m^2/s)
  alpha = (1.1944e6 + 4.3666e26/E^3) exp(-2.73e7/E)   (1/m)
  eta   = 340.75                       (1/m)

with E the field strength in V/m. All four are tabulated against E/N, which is what the chemistry files read.

The species are the same as in the CdrPlasma version of this example: electrons, and the immobile ions M+ and M-.
Ionization makes M+ and attachment makes M-, so the space charge is the same as with the paper's single ion density
n_i = n(M+) - n(M-). All three are Ito particles.

The three test cases differ in the background ionization and in photoionization:

  case 1: n_e = n_i = 1e13 m^-3, no photoionization
  case 2: n_e = n_i = 1e9 m^-3,  no photoionization
  case 3: n_e = n_i = 1e9 m^-3,  photoionization

Case 3 uses Monte Carlo photons with Zheleznyak's absorption function, which is the model the paper's three-term
Helmholtz fit approximates.

Run this script in this directory to rewrite bagheri2018_coefficients.dat and case1.json, case2.json, case3.json.
"""

import json
import math

# Gas number density at 1 bar and 300 K, which the chemistry files compute from the ideal gas law.
kB = 1.380649e-23
N = 1.0e5 / (kB * 300.0)


def alpha(E):
    return (1.1944e6 + 4.3666e26 / E**3) * math.exp(-2.73e7 / E)


def eta(E):
    return 340.75


def mobility(E):
    return 2.3987 * E**(-0.26)


def diffusion(E):
    return 4.3628e-3 * E**0.22


# E/N from 1 Td to 10000 Td, exponentially spaced.
numPoints = 2000
EN = [10.0 ** (4.0 * i / (numPoints - 1)) for i in range(numPoints)]

# Each coefficient is a block of its own, as E/N against the coefficient divided or multiplied by N.
blocks = [("E/N (Td)\talpha/N (m2)", lambda E: alpha(E) / N),
          ("E/N (Td)\teta/N (m2)", lambda E: eta(E) / N),
          ("E/N (Td)\tmu*N (1/m/V/s)", lambda E: mobility(E) * N),
          ("E/N (Td)\tD*N (1/m/s)", lambda E: diffusion(E) * N)]

with open("bagheri2018_coefficients.dat", "w") as f:
    f.write("Transport coefficients of Bagheri et al., Plasma Sources Sci. Technol. 27 095002 (2018), for dry air\n")
    f.write("at 1 bar and 300 K. Written by make_chemistry.py.\n\n")
    for header, coeff in blocks:
        f.write(header + "\n")
        for en in EN:
            f.write("%.8e\t%.8e\n" % (en, coeff(en * 1e-21 * N)))
        f.write("\n")


def table(header, column):
    return {"type": "table vs E/N",
            "file": "bagheri2018_coefficients.dat",
            "header": header,
            "E/N column": 0,
            column + " column": 1,
            "min E/N": 1,
            "max E/N": 10000,
            "num points": 1000,
            "spacing": "exponential"}


# The domain is the cylinder r < 1.25 cm, 0 < z < 1.25 cm.
radius = 1.25e-2
height = 1.25e-2
volume = math.pi * radius**2 * height

# The Gaussian seed of positive ions, N0 exp(-(r^2 + (z - z0)^2)/sigma^2). The 'gaussian distribution' draws the
# density exp(-|x - x0|^2/(2 radius^2)), so radius = sigma/sqrt(2). The seed holds N0 pi^(3/2) sigma^3 ions.
N0 = 5.0e18
sigma = 0.4e-3
seedIons = N0 * math.pi**1.5 * sigma**3
seedWeight = 1000


def gaussianSeed():
    return {"gaussian distribution": {"center": [0.0, 1.0e-2, 0.0],
                                      "radius": sigma / math.sqrt(2.0),
                                      "num particles": int(round(seedIons / seedWeight)),
                                      "weight": seedWeight}}


# A neutral seed of electron-ion pairs with the same Gaussian shape, peak density 1e14 m^-3, and unit weight. It
# leaves the space charge unchanged and starts the avalanches near the axis. Without it, the few background
# superparticles near the ion seed lie off the axis, and in axisymmetric coordinates each of them is a ring, so the
# avalanches start as rings around the axis.
pairDensity = 1.0e14


def pairSeed():
    return {"gaussian distribution": {"center": [0.0, 1.0e-2, 0.0],
                                      "radius": sigma / math.sqrt(2.0),
                                      "num particles": int(round(pairDensity * math.pi**1.5 * sigma**3)),
                                      "weight": 1}}


def background(density, weight):
    return {"uniform distribution": {"low corner": [0.0, 0.0, 0.0],
                                     "high corner": [radius, height, 0.0],
                                     "num particles": int(round(density * volume / weight)),
                                     "weight": weight}}


def chemistry(density, weight, photoionization):
    plasma = [
        {"id": "e", "Z": -1, "solver": "ito", "mobile": True, "diffusive": True,
         "mobility": table("E/N (Td)\tmu*N (1/m/V/s)", "mu*N"),
         "diffusion": table("E/N (Td)\tD*N (1/m/s)", "D*N"),
         "initial particles": [background(density, weight), pairSeed()]},
        {"id": "M+", "Z": 1, "solver": "ito", "mobile": False, "diffusive": False,
         "initial particles": [background(density, weight), gaussianSeed(), pairSeed()]},
        {"id": "M-", "Z": -1, "solver": "ito", "mobile": False, "diffusive": False}]

    reactions = [
        {"reaction": "e -> e + e + M+", "description": "Impact ionization", "type": "alpha*v", "species": "e",
         "include_dt_calc": True},
        {"reaction": "e -> M-", "description": "Attachment", "type": "eta*v", "species": "e",
         "include_dt_calc": False}]

    chem = {"gas": {"background species": [{"id": "N2", "molar fraction": {"type": "constant", "value": 0.8}},
                                           {"id": "O2", "molar fraction": {"type": "constant", "value": 0.2}}],
                    "law": {"id": "air",
                            "air": {"type": "ideal", "temperature": 300, "pressure": 1.0e5}}},
            "particle placement": {"method": "parent"},
            "alpha": table("E/N (Td)\talpha/N (m2)", "alpha/N"),
            "eta": table("E/N (Td)\teta/N (m2)", "eta/N"),
            "plasma species": plasma,
            "plasma reactions": reactions}

    if photoionization:
        # Zheleznyak's absorption function, with chi_min = 0.035 and chi_max = 2 in 1/(cm Torr), here in 1/(m Pa).
        torr = 133.322368
        chem["photon species"] = [{"id": "Y",
                                   "kappa": {"type": "stochastic B",
                                             "chi min": 0.035 * 100.0 / torr,
                                             "chi max": 2.0 * 100.0 / torr,
                                             "neutral": "O2"}}]

        # Photons produced in proportion to the ionization rate alpha |v_e| n_e, with the efficiency
        # xi nu_u/nu_i = 0.075 and the quenching factor p_q/(p + p_q), p_q = 40 mbar.
        reactions.append({"reaction": "e -> e + Y",
                          "description": "Photon production",
                          "type": "alpha*v",
                          "species": "e",
                          "efficiency": 0.075,
                          "quenching pressure": 4000.0,
                          "include_dt_calc": False})

        chem["photoionization"] = [{"reaction": "Y -> e + M+", "efficiency": 1.0}]

    return chem


# Background electrons and ions per computational particle: case 1 has 6e7 of each in the domain, cases 2 and 3 6e3.
for case, density, weight, photo in [(1, 1.0e13, 100, False), (2, 1.0e9, 1, False), (3, 1.0e9, 1, True)]:
    with open("case%d.json" % case, "w") as f:
        json.dump(chemistry(density, weight, photo), f, indent=2)
        f.write("\n")
