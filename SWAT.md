# SWAT2012 model documentation

The following notes cover SWATTools changes to the bundled Rev. 693 Fortran
source in [`SWATTools/model_code/`](SWATTools/model_code/). Source changes
require a rebuild to take effect in an executable.

## Implemented fixes and optimizations

- **Basin input parsing** ([`readbsn.f90`](SWATTools/model_code/readbsn.f90),
  `1cc9a9b`): Declare the comma position as an integer, matching the result
  of Fortran's `INDEX` intrinsic and its use as a loop index.
- **Dissolved-oxygen underflow** ([`subwq.f90`](SWATTools/model_code/subwq.f90)
  and [`watqual.f90`](SWATTools/model_code/watqual.f90), `da95eea`): Set
  oxygen after biochemical oxygen demand attenuation to zero when the
  exponential would fall below the normal double-precision range. Otherwise,
  retain the existing formula.
- **Daily Muskingum routing** ([`rtmusk.f90`](SWATTools/model_code/rtmusk.f90)):
  Compute bankfull wetted perimeter, bankfull discharge capacity, and routing
  coefficients once per reach-day instead of once per substep. This does not
  change timestep selection or the routing equations. On the 10-year test
  basin, reach, subbasin, and HRU outputs were byte-for-byte identical before
  and after the optimization in both routing modes.
- **Weather profiling; no cache added** ([`clicon.f90`](SWATTools/model_code/clicon.f90)):
  With ten synthetic elevation bands per subbasin in a 237-HRU, one-year
  benchmark, the elevation adjustment loop took about 5.4 ms (0.3% of total
  runtime). A 358-HRU case timed out, so the result does not rule out a
  bottleneck on other basins.

## Known issues not yet fixed

- **Daily Muskingum timestep selection** ([`rtmusk.f90`](SWATTools/model_code/rtmusk.f90)):
  The inherited routine does not enforce the lower timestep bound or recheck
  the upper bound after falling back to one-hour substeps. Five of seven
  reaches in the test basin exceeded the upper bound, giving the previous
  outflow a negative weight. Run completion does not validate peak flow or
  timing.
- **Routing-unit sediment transport** ([`readru.f90`](SWATTools/model_code/readru.f90)):
  The original reader commented out the input read for `tck` but still
  assigns it to the routing-unit sediment transport coefficient. The revised
  reader also leaves it undefined. Confirm the intended input layout and
  default before changing the reader.
- **Continuous fertilization** ([`confert.f90`](SWATTools/model_code/confert.f90)):
  The inherited `CSWAT=2` path uses an unassigned fertilizer index, `ifrt`,
  to look up organic nitrogen. The routine already loads the configured
  fertilizer ID into `it`.
- **Street sweeping** ([`sweep.f90`](SWATTools/model_code/sweep.f90) and
  [`sched_mgt.f90`](SWATTools/model_code/sched_mgt.f90)): The sweeping
  routine reads an unassigned curb fraction. The scheduler reads the
  configured value into a separate local variable but does not pass it on.
