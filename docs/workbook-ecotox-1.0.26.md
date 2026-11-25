# JILFEMA 1.0.26 · workbook ecotox and local file sizes

25 November 2026 · Europe/Brussels

## One workbook, independent compound sheets

Open **Ecotoxicology → Dose-response (EC10, EC50)** and enable **Analyse workbook sheets**. Use the Excel workbook already loaded in the sidebar or upload one in the ecotox panel. Each sheet remains an independent assay/compound. The new panel controls the dose-response worksheet; other analyses continue using the sidebar's selected data.

1. Choose **Sheets to include**, then select **Sheet / compound** to inspect a worksheet. Expand the preview; select **Show all rows** when needed.
2. Configure the concentration/response columns (or affected/exposed counts), concentration unit, grouping, models, ECx, interval and chart settings on that sheet.
3. Choose exactly which **Sheets to receive the settings**. The displayed count makes the scope explicit. Click **Apply current settings to selected sheets**.
4. Review the outcome table. Missing/non-numeric mapped columns are skipped with a reason; those sheets keep their previous settings. An instruction sheet is not silently treated as an assay.
5. Switch between compounds. Every sheet can be edited independently after copying. For example, copy EC10/EC50 to B and C, then change only B to EC20/EC50. A and C remain unchanged. Copying again deliberately replaces the chosen targets' settings.

Mappings, units, model/interval choices and dose-response chart settings are copied as a snapshot. Measurements, controls and fitted model objects are never copied between compounds. Derived fit-inspection choices remain sheet-specific. Equal column names do not prove matching units, exposure, controls or biological endpoints; review those assumptions before transferring settings.

The existing fitting engines are retained. A sheet is fitted when viewed. **Combined results from reviewed sheets** collects selected, already-fitted worksheets with workbook/sheet labels in every row; it does not automatically process all unvisited sheets. Applying new settings clears the targets' earlier results until they are reviewed again. Curve titles also retain the worksheet identity.

Save a `.jilfema` project to retain workbook tables, independent settings and reviewed endpoint results. Workbook-only edits trigger autosave too. Opening another project clears previous workbook controls/data. This workflow covers experimental dose-response, including its biomass-to-growth-rate input option; raw time-course OECD growth, plate design, SSD and QSAR evidence imports retain their existing workflows.

Use [the example workbook](templates/ecotox-multiple-sheets-example.xlsx) to try it. All example measurements are synthetic. The instruction sheet intentionally demonstrates an incompatible worksheet.

## File-size policy

| Route | Current behaviour |
|---|---|
| Desktop browser file upload | Configured maximum **30 GiB per file** / 30720 MiB. Restart after updating. Browser buffering still consumes memory. |
| Local MS path / linked sample list | Avoids browser buffering; the existing indexed readers handle compatible large acquisition formats. Real performance depends on hardware and format. |
| Local MS-format export | Existing local-disk writers avoid creating a browser-download copy. Choose the disk destination rather than the browser route for very large files. |
| Result-table local CSV export | New chunked writer, 30 GiB output ceiling, temporary-file cleanup and preservation of an existing destination on write/quota failure. No full CSV byte copy is constructed. |
| Excel / PDF / browser result exports | Retain their format/runtime constraints. An upload setting is not a guarantee that a 30 GiB workbook/report can be created or displayed. |
| Project archive | Retains the **1 GB unpacked** protection; it is not a container for 30 GiB raw acquisitions. Keep large source files locally and use the linked-file workflow. Oversized project exports are refused instead of producing a file that cannot reopen; failed autosaves preserve the previous snapshot and show an error. |
| Independent validation workbench / online APIs / model downloads | Retain their purpose-specific limits. These are not all raised to 30 GiB. |

For result tables, select **Local CSV export · save directly to disk**. Choose local CSV mode, enter a destination and save. Tables above 64 MiB estimated in-memory size default to this mode. The source DataFrame must still fit in RAM; this does not convert every statistical calculation into an out-of-core algorithm. Existing destinations require explicit overwrite selection.

No physical 30 GiB transfer/export has been benchmarked. Tests exercise configuration agreement, bounded staging with small synthetic inputs, CSV content roundtrip, quota failure, cleanup and preservation of the destination. Sufficient RAM/disk and format compatibility remain necessary. No extra dependency or paid service is introduced.

## Validation and screenshots

New checks exercise actual sheet switching, selective transfer, independent ECx edits, skipped incompatible sheets, project roundtrip/isolation, workbook-only autosave and atomic chunked CSV output. Existing ecotox numerical reference tests, growth, sequence import, project, workflow and application regressions are retained. Tablet source is regenerated.

Browser screenshots below use synthetic measurements and actual running controls:

![Independent worksheet settings](progress/1.0.26-workbook-settings.png)
![Separate worksheet results](progress/1.0.26-workbook-results.png)

### Completed checks

- Tested code revision: `09be8640a238a54df398ce60992eff0246311fe6`.
- [GitHub Actions run 45702347106](https://github.com/adibia316-jpg/JILFEMA/actions/runs/45702347106): the focused 11-script workbook/file-I/O suite passed on Linux and Windows; older Streamlit compatibility and native Windows launcher checks also passed. All four jobs succeeded.
- New tests cover selective transfer, independent edits, latest submitted control values, project replacement, workbook-only autosave, oversized-project refusal, preservation of the prior autosave and local CSV quota failures.
- Local ecotox numerical references, growth, sequence import, projects, workflow/reliability, application smoke checks, Help/Word-guide consistency and the regenerated tablet copy passed. Workbook tests also passed with pandas 3 and older Streamlit.
- Browser verification exercised a real Excel upload through the complete application, worksheet switching, targeted settings transfer and independent ECx edits. Screenshots use synthetic values. The earlier local preview additionally displayed diagnostic state; the final screenshots show the complete application.

This final record and refreshed screenshots change documentation only after the tested code revision. The final ZIP is CRC-checked and every archived tracked file is verified against its Git blob. No public app deployment or release is created. Restart after updating so the new upload configuration takes effect.

Copyright © 2026 Adibia .U. Nathan. All rights reserved. Existing third-party rights remain intact.
