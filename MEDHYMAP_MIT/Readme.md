# Temperature and salinity for the initial state

`medhymap_to_mit.py` builds the monthly temperature and salinity on the
MITgcm grid in one step, from the original MEDHYMAP yearly files in
`../MEDHYMAP/orig` and the ORAS5 files of `../ORAS5_MIT` (run
`oras5_to_mit.py` there first, the boundary conditions need it anyway):

    python3 medhymap_to_mit.py            # all the years in ../MEDHYMAP/orig
    python3 medhymap_to_mit.py 1979 1980

* Mediterranean: MEDHYMAP, interpolated as the ORAS5 data (inverse-distance
  weights of the 4 nearest wet points per level within 60 km, level above
  where there is none, linear in depth); it takes a few seconds a year.
* Atlantic (west of 5.6W), Black Sea and Sea of Azov: ORAS5. The Azov
  salinity of ORAS5 is the Black Sea one (~19): 8 is subtracted (~11).
* Marmara Sea: ORAS5 down to 15 m, Aegean water of MEDHYMAP at the
  Dardanelles sill depth (60 m) below 30 m, linear between. Below 800 m
  ORAS5 has Black Sea water in the Marmara troughs, deeper than in ORCA025.

The regions come from the sea mask (connectivity with the Bosphorus and the
Dardanelles cut), not from grid indices. Output in `temperature/` and
`salinity/` with the names `medhymap_v2_2_YYYY_ok_monMM.nc` that
`input/produce_mitgcm_input.py ic` reads. Months without ORAS5 are skipped.
