# Reservoir extraction

- Check active routing command 3 IDs with `read_project(model_dir).reservoirs`. A reach number, a stray `.res` input or a header-only `output.rsv` is not evidence of an active reservoir. Request reservoir series only for scenarios containing those IDs.
- Use `{"output_file":"output.rsv","column_name":"volume_m3","location":[1]}` for storage at reservoir 1, replacing the ID as appropriate. Use `output2.rsv` for ISPROJ=1. Reservoir observation and worker CSV names start with `rsv_` to distinguish same-numbered reaches.
- Check the 41 measurements against `SWATTools/model_code/header.f90` and the actual writes in `routres.f90`, `writem.f90` and `writea.f90`. The period follows the reservoir ID directly; daily rows use Julian day and trailing year even with ICALEN. Exclude annual summaries from monthly series and distinguish missing pre-construction dates (MORES/IYRES) from zero flow.
