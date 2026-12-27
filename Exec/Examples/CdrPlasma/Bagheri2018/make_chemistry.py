#!/usr/bin/env python3
"""Write the transport table and the chemistry files for the positive-streamer comparison of

  B. Bagheri, J. Teunissen, U. Ebert et al., "Comparison of six simulation codes for positive streamers in air",
  Plasma Sources Sci. Technol. 27 095002 (2018).

The paper prescribes analytic transport coefficients for dry air at 1 bar and 300 K (its section 2.2):

  mu_e  = 2.3987 E^-0.26               (m^2/V/s)
  D_e   = 4.3628e-3 E^0.22             (m^2/s)
  alpha = (1.1944e6 + 4.3666e26/E^3) exp(-2.73e7/E)   (1/m)
  eta   = 340.75                       (1/m)

with E the field strength in V/m. The mobility and diffusion coefficients are power laws, which the chemistry files
give exactly ('functionEN A'). alpha and eta are tabulated against E/N, which is what the chemistry files read.

The paper's model has electrons and one immobile ion density n_i, which grows with the net ionization alpha - eta.
Here n_i = n(M_plus) - n(M_minus): ionization makes M_plus and attachment makes M_minus, both immobile, so the space charge is the same
and the photoionization source can use alpha alone, as in the paper.

The three test cases differ in the background ionization and in photoionization:

  case 1: n_e = n_i = 1e13 m^-3, no photoionization
  case 2: n_e = n_i = 1e9 m^-3,  no photoionization
  case 3: n_e = n_i = 1e9 m^-3,  photoionization with the three-term Helmholtz fit of Bourdon et al.

Run this script in this directory to rewrite bagheri2018_coefficients.dat and chemistry1.json, chemistry2.json, chemistry3.json.
"""

import json
import math

# Gas number density at 1 bar and 300 K, which the chemistry files compute from the ideal gas law.
kB = 1.380649e-23
N = 1.0e5 / (kB * 300.0)


def alpha(E):
    return (1.1944e6 + 4.3666e26 / E**3) * math.exp(-2.73e7 / E)


eta = 340.75

# E/N from 1 Td to 10000 Td, exponentially spaced.
numPoints = 2000
EN = [10.0 ** (4.0 * i / (numPoints - 1)) for i in range(numPoints)]

with open("bagheri2018_coefficients.dat", "w") as f:
    f.write("Transport coefficients of Bagheri et al., Plasma Sources Sci. Technol. 27 095002 (2018), for dry air\n")
    f.write("at 1 bar and 300 K. Written by make_chemistry.py.\n\n")
    f.write("E/N (Td)\talpha/N (m2)\n")
    for en in EN:
        E = en * 1e-21 * N
        f.write("%.8e\t%.8e\n" % (en, alpha(E) / N))
    f.write("\n")
    f.write("E/N (Td)\teta/N (m2)\n")
    for en in EN:
        f.write("%.8e\t%.8e\n" % (en, eta / N))
    f.write("\n")


def table(header, column):
    return {"lookup": "table E/N",
            "file": "bagheri2018_coefficients.dat",
            "header": header,
            "E/N": 0,
            column: 1,
            "min E/N": 1,
            "max E/N": 10000,
            "points": 1000,
            "spacing": "exponential",
            "plot": True}


# The Gaussian seed of positive ions, N0 exp(-(r^2 + (z - z0)^2)/sigma^2). The chemistry files' 'gauss2' is
# amplitude * exp(-|x - x0|^2/(2 radius^2)), so radius = sigma/sqrt(2).
seed = {"radius": 0.4e-3 / math.sqrt(2.0), "amplitude": 5.0e18, "position": [0.0, 1.0e-2, 0.0]}

# Bourdon et al.'s three-term fit, in SI units: lambda in 1/(m Pa), A in 1/(m^2 Pa^2). The paper gives them in
# cm^-1 Torr^-1 and cm^-2 Torr^-2: lambda = (0.0553, 0.1460, 0.8900), A = (1.986e-4, 0.0051, 0.4886).
torr = 133.322368
bourdon = [(lam * 100.0 / torr, A * 1.0e4 / torr**2) for lam, A in [(0.0553, 1.986e-4), (0.1460, 0.0051), (0.8900, 0.4886)]]


def chemistry(background, photoionization):
    plasma = [
        {"name": "e", "Z": -1, "mobile": True, "diffusive": True,
         "mobility": {"lookup": "functionEN A", "c1": 2.3987, "c2": -0.26, "c3": 0.0},
         "diffusion": {"lookup": "functionEN A", "c1": 4.3628e-3, "c2": 0.22, "c3": 0.0},
         "initial data": {"uniform": background}},
        {"name": "M_plus", "Z": 1, "mobile": False, "diffusive": False,
         "initial data": {"uniform": background, "gauss2": [seed]}},
        {"name": "M_minus", "Z": -1, "mobile": False, "diffusive": False,
         "initial data": {"uniform": 0.0}}]

    reactions = [
        {"description": "Impact ionization", "reaction": "e -> e + e + M_plus", "lookup": "alpha*v", "species": "e"},
        {"description": "Attachment", "reaction": "e -> M_minus", "lookup": "eta*v", "species": "e"}]

    photons = []
    photoReactions = []

    if photoionization:
        for j, (lam, A) in enumerate(bourdon):
            name = "Bourdon%d" % (j + 1)

            photons.append({"name": name, "kappa": "helmholtz", "neutral": "O2", "lambda": lam})

            # Excited states produced in proportion to the ionization rate alpha |v_e| n_e, with the efficiency
            # xi nu_u/nu_i = 0.075 and the quenching factor p_q/(p + p_q), p_q = 40 mbar.
            reactions.append({"description": "Photon production (%s)" % name,
                              "reaction": "e -> e + " + name,
                              "lookup": "alpha*v",
                              "species": "e",
                              "scale": 0.075,
                              "quenching pressure": 4000.0})

            photoReactions.append({"reaction": name + " -> e + M_plus",
                                   "helmholtz": {"A": A, "lambda": lam, "species": "O2"}})

    # The chemistry files take the pressure in atm; the paper uses 1 bar.
    chem = {"gas": {"law": "ideal", "temperature": 300, "pressure": 1.0e5 / 101325.0, "plot": False,
                    "neutral species": [{"name": "N2", "molar fraction": 0.8}, {"name": "O2", "molar fraction": 0.2}]},
            "plasma species": plasma,
            "alpha": table("E/N (Td)\talpha/N (m2)", "alpha/N"),
            "eta": table("E/N (Td)\teta/N (m2)", "eta/N"),
            "plasma reactions": reactions,
            "domain reactions": [],
            "electrode reactions": [{"reaction": "@ -> extrap", "@": ["e"]}],
            "dielectric reactions": []}

    if photoionization:
        chem["photon species"] = photons
        chem["photo reactions"] = photoReactions

    return chem


for case, background, photo in [(1, 1.0e13, False), (2, 1.0e9, False), (3, 1.0e9, True)]:
    with open("chemistry%d.json" % case, "w") as f:
        json.dump(chemistry(background, photo), f, indent=2)
        f.write("\n")
