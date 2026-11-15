# JILFEMA for tablets and phones (Android, iPad, Chromebook, any browser)

This folder is a complete copy of JILFEMA that runs **inside a web browser**. It needs no Python
installation and no computer. **Pyodide** (Python compiled to WebAssembly) and **stlite** (Streamlit for
the browser) run Python and the scientific packages on the tablet itself.

- **Calculations stay on the device.** Nothing you load is uploaded.
- **Works offline after the first start.** The first start downloads Python and the packages (about
  60–100 MB) and keeps them. After that, JILFEMA starts without internet, even in flight mode.
- **Installs like an app** with its own icon on the home screen.

## Online biology workflows

Version 1.0.11 adds public NCBI sequence retrieval, PubChem assay observations and
PubMed phenotype literature, with references and local export. Browser-worker
requests use the service's CORS permissions; physical iPad operation is not yet
verified. Sequence parsing/analysis needs Biopython. Download FASTA/GenBank and source
CSV files for later offline use; observed assay data remain separate from predictions.

## Offline compounds and optional online search

Version 1.0.10 includes the extended offline compound library and shared PubChem
finder. Online access requires internet and browser/service compatibility; physical
iPad online operation is not yet verified. Structure prediction still requires RDKit.
Saved identities include PubChem URLs and access timestamps; computed toxicity is
labelled as a model estimate, not a downloaded experimental result.

## What is different from the computer version

| Works on the tablet | Limited or missing |
|---|---|
| All statistics, calibration, DoE, multivariate, kinetics, water quality, ecotoxicology, chart builder | Calculations are slower (about 2–5×). The first start takes 20–60 s. |
| Excel, CSV, HTML, Word and PDF downloads | Charts in Word/PDF are redrawn in a simpler style (matplotlib). Use the camera icon on a chart for an exact PNG. |
| Opening mzML/MGF/MSP files that fit in the tablet's memory | No Waters/Thermo/Agilent converters and no opening by file path. Convert raw files on a computer first. |
| Structure drawings, compound candidates with in-silico fragmentation, transformation-product prediction (RDKit) | RDKit is loaded only if the tablet's Python (Pyodide) ships it. JILFEMA checks this at start-up; if it is missing, these features are switched off and everything else works. |
| Bootstrap and Williams-test simulations | These use fewer resamples (200 bootstrap, 50 000 Williams), so their results vary a little more. |

The code is the same as the computer version. The differences above are switched by
`jilfema/platform.py` (`IS_BROWSER`).

## Folder contents

| File | Purpose |
|---|---|
| `app/` | Copy of `app.py` and the `jilfema` package. **Do not edit here**: change the main code and rebuild. |
| `app.json` | List of app files, packages (and optional ones such as RDKit, with the Pyodide address to check them), and the version tag |
| `index.html` | The start page that loads stlite and JILFEMA |
| `sw.js` | Offline cache (service worker) |
| `manifest.webmanifest`, `icons/` | App name and icon for "Add to Home screen" |
| `vendor/stlite/` | stlite itself, 33 MB, downloaded by `build.py`. It is not stored in git. |
| `build.py` | Copies the code into `app/` and downloads stlite (checksum-verified) |

## Building

After changing JILFEMA, update this folder with:

```
python tablet/build.py
```

`tests/test_tablet.py` fails if `app/` is out of date.

## Trying it on a computer

```
cd tablet
python -m http.server 8000
```

Then open <http://localhost:8000> in Chrome or Edge.

## Putting it on a tablet

A browser installs web apps only from an **https** address (or from `localhost`). The `tablet` folder,
including `vendor/`, must therefore be published once on a web host. Options:

1. **A static web host** such as Netlify, Cloudflare Pages, a university web space, or GitHub Pages
   (GitHub Pages needs a public repository or a paid plan). Upload the `tablet` folder. The app code
   becomes downloadable, but **no data ever is**: data only exists on each device.
2. **An Android app file (APK)** that contains everything, so nothing is hosted (a later option). It needs
   Android build tools, and iPad is not covered.

Then, on the tablet:

- **Android (Chrome):** open the address, wait for JILFEMA to start once, then use the menu (⋮) →
  **Install app** or **Add to Home screen**.
- **iPad / iPhone (Safari):** open the address, then **Share** → **Add to Home Screen**.

Open it once with internet. Afterwards it works offline. Updates arrive automatically the next time the
tablet is online.

## Status

- Tested: every page runs in browser mode (`JILFEMA_BROWSER=1`), including Word/PDF reports with redrawn
  charts.
- Tested in Chromium: the page loads, stlite starts, the offline cache is registered, and files downloaded
  by Python's worker are stored for offline use.
- Not yet tested: a full start with Pyodide's packages, because the build environment could not reach the
  Pyodide CDN (`cdn.jsdelivr.net`). Test on the tablet before relying on it.

Version 1.0.12 adds the shared source-evidence review/import and target polarity/completeness updates. Public online requests remain subject to provider/browser support; authenticated CompTox automation requires desktop transport. Reference portals remain available. Physical iPad execution has not been verified.

Version 1.0.13 adds EPI evidence review/import, optional direct EPI Web Suite requests, preserved name/SMILES upload labels and chart colour controls. Browser requests depend on provider CORS support; physical iPad execution was not verified. Import saved EPI JSON for offline review.

Version 1.0.14 adds saved Toolbox evidence review. Live Toolbox access requires desktop Python on the Toolbox computer; browser-only clients cannot use a laptop service through their own loopback address. MS source/inactive-injection checks are included.

Version 1.0.15 adds endpoint evidence entry/import, cyanobacteria and AR/ER context, EC10/EC50 table filters and selectable organism plots. Missing prediction values remain missing. Physical iPad execution is unverified.

Version 1.0.16 includes offline mode-of-action summaries, referenced annotations, CSV/JSON evidence and optional PubChem lookup. Physical iPad execution remains unverified.

## Compact endpoint comparison (1.0.17)

The shared endpoint view supports removable/restorable columns, source-result choices, expandable study details and horizontal log-axis charts. CSV exports match the visible compact columns; Excel includes the comparison and source evidence sheets. Synthetic Linux browser tests do not establish physical iPad compatibility.

## Minimal target method (1.0.18)

Compound and m/z suffice for peak extraction; optional columns retain stored method settings. Imported checkbox/text fields are normalized before editing. Calibrated concentration requires standards and levels. Physical iPad execution remains unverified.

## Credits and references (1.0.18)

Report → Credits & references collects saved source metadata, allows manual review, exports APA-style or numbered drafts and inserts a bibliography into reports. Software metadata availability depends on the browser runtime. References and selection choices remain local and persist in project files.

## Quan peak tolerance (1.0.19)

The quantification peak panel supports ppm/Da tolerance edits and optional active-batch re-extraction when raw runs are loaded. Stored traces alone cannot change extraction windows. Full reprocessing remains subject to browser memory limits; physical iPad operation is not verified.

## MS workflow audit (1.0.20)

The shared Python MS code includes stronger method/level validation, numerical calibration and confirmation checks, spectrum filtering, library/suspect fixes and selected-peak diagnostic ZIPs. R documentation is a method reference only. Vendor converters still require a desktop; browser memory and physical iPad verification limits remain.
