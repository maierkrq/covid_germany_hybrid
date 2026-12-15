# covid_germany_hybrid Docker image

This repo builds a Docker image for the Kaskade7-based `covid_germany_hybrid`
model for Germany. The image is built and pushed to a registry; anyone who
wants to run the model pulls it and supplies the (confidential) model
input data via a local mount at run time.

## Publication and reproducibility

The hybrid modeling framework is described in the following paper:

- Kehrer, K. and Conrad, T. O. F. (2026).
  [Mobility-Informed Coupling of ABM, PDE, and ODE Models for Pandemic Simulation in Germany](https://arxiv.org/abs/2606.20652).

The software version used to generate the results reported in the paper,
together with selected input data and simulation results, is archived on
[Zenodo](https://doi.org/10.5281/zenodo.25096111).

Due to data access restrictions, not all input data required to reproduce
the simulation results can be made publicly available. Further information
on data availability is provided in the paper.

This GitHub repository may contain newer versions of the code.
To reproduce the results reported in the paper, please use the archived
software version on Zenodo.

## Building and publishing the image

### 1. Download the Kaskade dependencies (one-time, or when they change)

The build only needs a small subset of `lakefs://sandbox/main/RAW/work/input/`
— the parts actually referenced by
`kaskade7_test/Makefile.Local` → `installed/Makefile.Local` (~2.5GB out of the
full ~25GB tree). Requires `lakectl` configured with lakeFS credentials
(`~/.lakectl.yaml` or equivalent).

```bash
cd covid_germany_hybrid

BASE="lakefs://sandbox/main/RAW/work/input/KaskadeDependencies"
DEST="deps"

lakectl fs download "$BASE/Kaskade7.5Dependencies-10.2/installed/Makefile.Local" \
  "$DEST/KaskadeDependencies/Kaskade7.5Dependencies-10.2/installed/Makefile.Local"
lakectl fs download "$BASE/Kaskade7.5Dependencies-10.2/installed/lib/" \
  "$DEST/KaskadeDependencies/Kaskade7.5Dependencies-10.2/installed/lib/" --recursive
lakectl fs download "$BASE/Kaskade7.5Dependencies-10.2/installed/lib64/" \
  "$DEST/KaskadeDependencies/Kaskade7.5Dependencies-10.2/installed/lib64/" --recursive
lakectl fs download "$BASE/Kaskade7.5Dependencies-10.2/installed/include/" \
  "$DEST/KaskadeDependencies/Kaskade7.5Dependencies-10.2/installed/include/" --recursive
lakectl fs download "$BASE/MKL/mkl/lib/intel64/" \
  "$DEST/MKL/mkl/lib/intel64/" --recursive
lakectl fs download "$BASE/MKL/mkl/include/" \
  "$DEST/MKL/mkl/include/" --recursive
```

This populates `./deps/` (gitignored — never committed, ~2.5GB). You only
need to redo this when the Kaskade dependency versions actually change, not
on every build.

> **Large-file downloads may fail with `stream error: ... CANCEL`.** Some of
> the larger objects (e.g. `libmkl_core.so`, ~664MB) can hit HTTP/2
> stream-reset errors at `lakectl`'s default parallelism. If a download
> fails this way, retry with `-p 1` (single-threaded):
> `lakectl fs download ... --recursive -p 1`.

### 2. Build the image

By default, the `covid` program is compiled:
```bash
docker build -t ghcr.io/the-episerve-consortium/kaskade-covid-germany:<tag> .
```

To compile a different program, set the `PROGRAM` build argument. The available alternatives are `no_zero_covid` or `create_trajectories`:
```bash
docker build \
  --build-arg PROGRAM=no_zero_covid -t ghcr.io/the-episerve-consortium/kaskade-covid-germany:<tag> .
```

`PROGRAM` is only required at build time. The selected program is already included in the resulting image and does not need to be specified again with `docker run`.

`deps/` and `kaskade7_test/` are the only build inputs; no secrets, no
network access to lakeFS needed at this step.

### 3. Test it locally

```bash
docker run --rm \
  -v /local/path/to/input_data:/root/covid_germany_hybrid/kaskade7_test/work/input_data:ro \
  -v /local/path/to/output:/root/covid_germany_hybrid/kaskade7_test/work/output \
  ghcr.io/the-episerve-consortium/kaskade-covid-germany:<tag>
```

### 4. Push to the registry

```bash
docker push ghcr.io/the-episerve-consortium/kaskade-covid-germany:<tag>
```

Requires `docker login ghcr.io` with an account/token that has write access
to the `the-episerve-consortium` org.

### Publishing after a source-only change

If you changed code under `kaskade7_test/` (e.g. tweaking a parameter like
`num_threads` in `covid.cpp`) without changing the Kaskade dependencies
themselves, skip step 1 — `deps/` is unaffected and doesn't need
redownloading. Just repeat steps 2–4 with a bumped tag (e.g. `v0.1.2` →
`v0.1.3`), and commit/push the source change to git so the tag is traceable
back to the commit that produced it.

## For end users: running the model

### 1. Pull the image

```bash
docker pull ghcr.io/the-episerve-consortium/kaskade-covid-germany:<tag>
```

Available tags/versions:
https://github.com/orgs/the-episerve-consortium/packages/container/package/kaskade-covid-germany

### 2. Get the model input data

The model needs `work/input_data` (confidential — e.g. `Berlin_V_*.bin`,
case data by state) available locally. This is **not** included in the
image; obtain it separately (e.g. from lakeFS at
`lakefs://sandbox/main/RAW/work/input_data/`) and note its local path.

```bash
lakectl fs download "lakefs://sandbox/main/RAW/work/input_data/" \
  /local/path/to/input_data --recursive
```

If this fails with a `stream error: ... CANCEL` on a large file, retry with
`-p 1` — see the note in the "Building and publishing the image" section
above.

### 3. Run it

```bash
docker run --rm \
  -v /local/path/to/input_data:/root/covid_germany_hybrid/kaskade7_test/work/input_data \
  -v /local/path/to/output:/root/covid_germany_hybrid/kaskade7_test/work/output \
  ghcr.io/the-episerve-consortium/kaskade-covid-germany:<tag>
```

- `input_data` mount: read-only is fine, e.g. add `:ro` to that `-v` flag.
- `output` mount: needs to be writable; results land under
  `output/output_data_optim_<N>/...` on the host.
