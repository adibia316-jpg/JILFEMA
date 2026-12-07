# Review table layouts · 1.0.32

MS review: choose Essential, Calibration, Peak and IS, Blank correction, All columns or Custom. Custom lets you hide/restore columns; table height is Compact or Expanded. The first checkbox selects the injection shown in the linked panels. Duplicate sample labels retain Filename in preset views. These views do not recalculate or discard underlying editor fields. No flags means no configured warnings, not analytical approval. Use Calibration view to edit sample types/levels or exclude standards; Peak and IS exposes per-injection ISTD settings. Blank correction exposes before-blank values and correction status even if no valid subtraction was possible. Review the reason before reporting a concentration.

Ecotox: expand Table options to hide/restore columns and optionally show source names beside values. Choose results and sources can focus on one compound; other compounds' saved choices remain. Each endpoint cell still contains one selected record. Evidence is not averaged and missing cyanobacteria data is not filled from green algae. Compact downloads follow displayed columns; the Excel evidence sheets retain the underlying evidence.

## Demonstration screenshots

These are actual Streamlit screens using synthetic records, not analytical validation.

![MS before](progress/1.0.32-ms-before.png)

![MS essential review](progress/1.0.32-ms-after.png)

![Ecotox source review](progress/1.0.32-ecotox.png)

## Scope and verification

The numerical extraction, integration, calibration and endpoint selection backends are unchanged. Table presets operate through column visibility on the complete editor frame. No new dependency is required. Targeted interface tests check layout switching, retained result values, injection identity, source selection and evidence exports. Real vendor agreement remains to be established using representative data.

Local checks completed: six-layout value/identity preservation, hidden editor data, injection switching and standard exclusion; unavailable-blank audit columns; endpoint source selection, optional source labels and Excel evidence exports; full-app integration/window controls and internal-standard/calibration-level edits; Help generation and tablet-copy parity. The layout and endpoint checks also pass with Streamlit 1.45.0. Screenshots were captured in headless Chromium without Streamlit exceptions. This update does not claim that every analysis page has been redesigned or that real-instrument numerical agreement has been established.

No new Actions run was started for this interface-only update, conserving minutes. The layout test is included in future full/focused endpoint runs and the older-Streamlit job. Version 1.0.31's recorded Linux/Windows processing/export checks remain in its own audit document; they are not represented as a run of 1.0.32.
