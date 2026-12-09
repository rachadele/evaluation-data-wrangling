
## Data not in git

Donor and sample metadata tables are not tracked. `bin/wrangle_eric_data.py` and `bin/wrangle_geo_data_hsap.py` read the published supplementary tables (Lau et al. 2020 PNAS sd01, Lim et al. 2022 Nat Commun MOESM8, Pineda et al. 2024 Cell mmc1, GSE237718 mmc2). Download them from the journal or GEO into `meta/eric_metadata/` and `meta/GEO_meta/` under DATA_ROOT.
