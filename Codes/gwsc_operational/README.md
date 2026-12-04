# Operational arm (mirror of the GWSC repository)

Copy of the operational code in
`Global-Water-Security-Center/gwsc-drought-indices`. The GWSC repository is the
source of truth and the only one deployed to Databricks; edit there, then copy
the folders here. The Databricks bundle file is not copied, so nothing here can
be deployed.

Mirrored from: `main` at 2ed5698 and the `cmip6` branch at 1593c2e (CMIP6
steps C1 to C5 and the CMIP6 sections of ARCHITECTURE.md).

| Folder | Contents |
|--------|----------|
| `era5_pipeline/` | ERA5 arm: monthly rainfall, SPI, drought detection, frozen SPI parameters |
| `nmme_pipeline/` | NMME seasonal forecast arm, run in the same job as ERA5 |
| `cmip6_pipeline/` | CMIP6 projection arm (in progress) |
| `figure_generation/` | R project for the figures and tables |

`Codes/v2_pipeline/` and `Codes/operational/` hold the earlier versions of the
ERA5 and NMME code and are no longer updated.
