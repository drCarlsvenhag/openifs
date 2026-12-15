# CLUST runtime data v1

The files in this directory are the original OpenIFS CLUST port inputs.
DLPNO is the default dataset and is based on the input data of Besel et al.
(2020). The RICC2 table is retained for legacy comparisons. Both are paired
with the galactic cosmic-ray ionization table based on Usoskin and Kovaltsov
(2006). See the legacy metadata in the dataset subdirectories.

The descriptor records the five axes, their units and log scaling, and the
value count. The binary stores the rate array as big-endian IEEE binary32
values in Fortran array order. The existing byte-swap loader assumes native
little-endian input reads. The legacy handling of nonpositive and NaN table
entries and log-rate interpolation is retained. Verify the input bytes
with `sha256sum -c SHA256SUMS` from this directory.

The port does not record dataset-specific redistribution terms. Confirm those
terms before adding these files to an upstream OpenIFS data release.

## Running CLUST

Stage the whole directory as `clust` in the run directory, for example:

```sh
ln -s /path/to/installed/openifs-data/clust /path/to/run/clust
```

Set the switches in the run's existing `&NAEAER` in `fort.4`:

```fortran
NPF_CLUST = .TRUE.,
CLUST_DATA_DIR = 'clust',
CLUST_TABLE = 'DLPNO',
```

With the default relative path, the model uses its working directory. An
absolute `CLUST_DATA_DIR` can point directly at a shared installation, in
which case no run-directory link is required. Set `CLUST_TABLE = 'RICC2'`
for the legacy variant. CLUST uses the `nsnucl=1` path. With
`NPF_CLUST = .FALSE.` (default), these files are not needed.
