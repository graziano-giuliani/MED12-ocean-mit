"""Observational reference values for the integrated metrics.

Each entry: metric, value, low, high (range or +- uncertainty), units,
source, checked.  'checked' says how the number was verified when it was
entered: 'abstract' (read in the abstract or in a review quoting the paper)
or 'unverified' (from memory of the literature: check the paper before
using it in a publication).

Sign conventions are those of the sections in sections.py (positive into
the basin named in the comment of the section).
"""

KM3YR = 1.0e9 / (365.25 * 86400.0) / 1.0e6     # km3/yr -> Sv

REFERENCES = [
    # Gibraltar, positive into the Mediterranean
    dict(metric='Gibraltar inflow', value=0.81, low=0.75, high=0.87,
         units='Sv', source='Soto-Navarro et al. 2010, JGR 115, C10023',
         checked='abstract'),
    dict(metric='Gibraltar outflow', value=-0.78, low=-0.83, high=-0.73,
         units='Sv', source='Soto-Navarro et al. 2010, JGR 115, C10023',
         checked='abstract'),
    dict(metric='Gibraltar outflow', value=-0.85, low=-0.88, high=-0.82,
         units='Sv', source='Sammartino et al. 2015, Espartel ADCP '
         '2004-2014', checked='abstract'),
    dict(metric='Gibraltar net', value=0.038, low=0.04, high=0.11,
         units='Sv', source='range of estimates quoted by Harzallah et '
         'al. 2018, Clim Dyn; mean of Soto-Navarro et al. 2010',
         checked='abstract'),
    # Sicily, positive into the eastern basin
    dict(metric='Sicily inflow', value=1.1, low=0.8, high=1.4, units='Sv',
         source='Astraldi et al. 1999 (mean); seasonal range 0.8-1.4 Sv '
         'of Beranger et al. 2004', checked='unverified'),
    # Corsica, positive northward
    dict(metric='Corsica net', value=0.62, low=0.54, high=0.70, units='Sv',
         source='Astraldi and Gasparini 1992, yearly means 0.54-0.7 Sv '
         '(winter about 0.8, summer < 0.1)', checked='abstract'),
    # Otranto, positive into the Adriatic
    dict(metric='Otranto inflow', value=0.90, low=0.86, high=0.94,
         units='Sv', source='Yari et al. 2012, current meters 1994-95',
         checked='abstract'),
    dict(metric='Otranto outflow', value=-0.94, low=-1.25, high=-0.63,
         units='Sv', source='Yari et al. 2012, current meters 1994-95',
         checked='abstract'),
    # Dardanelles, positive into the Sea of Marmara (model section at the
    # Canakkale narrows, between the two ends measured by Jarosz)
    dict(metric='Dardanelles net', value=-367 * KM3YR,
         low=-367 * KM3YR, high=-158 * KM3YR, units='Sv',
         source='Jarosz et al. 2013, one year of ADCP: upper minus lower '
         'layer, 367 km3/yr at the Marmara end, 158 at the Aegean end',
         checked='abstract'),
    # Bosphorus, positive into the Black Sea
    dict(metric='Bosphorus net', value=-300 * KM3YR, low=-400 * KM3YR,
         high=-100 * KM3YR, units='Sv',
         source='water budget estimates of about 300 km3/yr; ADCP periods '
         'with more than 100 km3/yr', checked='abstract'),
    # basin budgets of the Mediterranean (MED)
    dict(metric='MED surface heat flux', value=-5.0, low=-7.0, high=-1.0,
         units='W m-2', source='Jorda et al. 2017, Prog Oceanogr 156; '
         'balanced by the Gibraltar heat transport', checked='unverified'),
    dict(metric='MED E-P-R', value=0.55, low=0.4, high=0.7, units='m yr-1',
         source='Jorda et al. 2017; Mariotti et al. 2002',
         checked='unverified'),
    # river discharge into the basins (block rivers), km3/yr; single
    # values, no range
    dict(metric='MED river discharge', value=357.0, low=357.0, high=357.0,
         units='km3 yr-1', source='Ludwig et al. 2009, Prog Oceanogr 80 '
         '(value used in CHyM-roff experiments/med.yaml)',
         checked='unverified'),
    dict(metric='BlackSea river discharge', value=400.0, low=400.0,
         high=400.0, units='km3 yr-1', source='Ludwig et al. 2009, Prog '
         'Oceanogr 80 (value used in CHyM-roff experiments/med.yaml)',
         checked='unverified'),
    dict(metric='Adriatic river discharge', value=5700 * 0.031557,
         low=5700 * 0.031557, high=5700 * 0.031557, units='km3 yr-1',
         source='Raicich 1996, about 5700 m3/s', checked='unverified'),
]


def table():
    import pandas as pd
    return pd.DataFrame(REFERENCES)


def lookup(metric):
    return [r for r in REFERENCES if r['metric'] == metric]
