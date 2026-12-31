# medeval: evaluation of the MED-12 ocean of RegCM-ES

Diagnostics of the MITgcm MED-12 ocean from the CORDEX-CMIP6 files that
`tools/mitgcmtonc.py` writes, against the metrics used in the literature for
the Mediterranean.  There is no community evaluation package for the
Mediterranean; the metrics follow what the Med-CORDEX model evaluations
(Sevault et al. 2014; Harzallah et al. 2018; Llasses et al. 2018), the
Copernicus Mediterranean validation reports (QUID) and the budget review of
Jordà et al. (2017) compute, so that the results can be compared with them.

## Blocks

| block   | what                                                                   | data written            |
|---------|------------------------------------------------------------------------|-------------------------|
| regions | basins cut by the strait sections, IHO sub-basins, map of the sections | `data/regions.nc`, `tables/sections.csv`, `tables/basins.csv` |
| drift   | volume means of T and S in 0-150, 150-600, 600 m-bottom and the column, per basin and sub-basin; heat and salt content | `data/drift.nc` |
| straits | net, inflow and outflow volume transport, heat and salt transport, mean profile, at Gibraltar, Sicily, Messina, Corsica, Otranto, Dardanelles, Bosphorus | `data/straits.nc` |
| budget  | heat, freshwater and salt budgets of MED, WMED, EMED, Adriatic, Black Sea: surface fluxes, strait transports, content tendency, residual | `data/budget.nc` |
| rivers  | CHyM discharge (daily `friver`) against GRDC stations, matched by position and catchment area (from CHyM-roff `grdc_plot.py`); CHyM outlets (`rivo`) given to the basin of the nearest wet MITgcm cell against the river water MITgcm received there (`frivo`), which shows dropped or misrouted rivers. Needs the `rivers` section of the config; GRDC data are only read | `data/rivers.nc`, `tables/rivers_stations.csv`, `tables/rivers_outlets.csv` |

`tables/metrics.csv` has the time means of the integrated metrics next to
the reference values of `medeval/reference.py` (with source, and whether the
value was checked in the abstract or is still to be checked in the paper).

### Sections and basins

Each strait is a straight line between two points on land; its faces are
the native u and v faces that the line cuts (`medeval/sections.py`), so the
transports are exact sums of `umo`, `vmo` (and `uthmo`, `usltmo`, ...)
times the face lengths and layer thicknesses of the MITgcm grid.  The
basins are the parts of the ocean that the wall sections cut apart
(`medeval/regions.py`); a leak in a section is an error.  The side of each
strait is found from the basins, so the internal straits cancel in the
budget of the whole Mediterranean (MED = WMED + EMED + Adriatic).

## Running

On Leonardo, with the `modules_new` environment (Python 3.13):

    cd /leonardo_work/IscrC_NC-RegCM/coupled/evaluation
    cp $PRJ/evaluation/config.yaml .          # then edit paths and period
    python3 $PRJ/evaluation/run_eval.py config.yaml regions
    sbatch $PRJ/evaluation/run_eval.job config.yaml drift straits budget

(`$PRJ` is the MED12-ocean-mit checkout.)  The first run reads the MITgcm
grid from the run dir and caches it in `output/cache/grid.nc`.  The blocks
reuse their data files; pass `--redo` after new years of output.

Tests (synthetic grid): `python3 -m pytest -q evaluation/tests`.

## Next blocks

- seasonal cycles of SST, SSS, sea level and mixed layer by sub-basin
  against the Copernicus Med SST L4 reprocessed product (from 1981-08),
  T/S climatologies (SeaDataNet, EN4) and Houpert et al. (2015);
- surface fluxes against ERA5, OAFlux, CERES and GPCP;
- upwelling and downwelling: Ekman index from the wind stress along the
  coast (Bakun and Agostini 2001; WUDI of Odic et al. 2022), w below the
  mixed layer, coastal SST response;
- deep and intermediate water formation: maximum mixed layer depth, area
  deeper than 1000 m in the Gulf of Lion, southern Adriatic and Aegean,
  formation rates (Somot et al. 2018).

## References

- Harzallah, A., et al. (2018), Long term evolution of heat budget in the
  Mediterranean Sea from Med-CORDEX forced and coupled simulations, Clim.
  Dyn., doi:10.1007/s00382-016-3363-5.
- Jarosz, E., et al. (2013), Observed volume fluxes and mixing in the
  Dardanelles Strait, J. Geophys. Res.
- Jordà, G., et al. (2017), The Mediterranean Sea heat and mass budgets:
  Estimates, uncertainties and perspectives, Prog. Oceanogr. 156, 174-208,
  doi:10.1016/j.pocean.2017.07.001.
- Llasses, J., et al. (2018), Heat and salt redistribution within the
  Mediterranean Sea in the Med-CORDEX model ensemble, Clim. Dyn.
- Sammartino, S., et al. (2015), Ten years of marine current measurements
  in Espartel Sill, Strait of Gibraltar, J. Geophys. Res.
- Sevault, F., et al. (2014), A fully coupled Mediterranean regional
  climate system model: design and evaluation of the ocean component for
  the 1980-2012 period, Tellus A 66, 23967.
- Soto-Navarro, J., et al. (2010), Estimation of the Atlantic inflow
  through the Strait of Gibraltar from climatological and in situ data, J.
  Geophys. Res. 115, C10023, doi:10.1029/2010JC006302.
- Yari, S., et al. (2012), Direct estimate of water, heat, and salt
  transport through the Strait of Otranto, J. Geophys. Res.
- Bakun, A., and V. N. Agostini (2001), Seasonal patterns of wind-induced
  upwelling/downwelling in the Mediterranean Sea, Sci. Mar. 65, 243-257.
- Odic, R., et al. (2022), Sporadic wind-driven upwelling/downwelling and
  associated cooling/warming along north-western Mediterranean coastlines,
  Cont. Shelf Res.
