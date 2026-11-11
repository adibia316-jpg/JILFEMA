// Builds JILFEMA_validation_guide.docx
const fs = require("fs");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, Table, TableRow, TableCell, WidthType, ShadingType,
  AlignmentType, LevelFormat, Footer, PageNumber, TableOfContents, BorderStyle, PageBreak,
} = require("docx");

const VERSION = "main @ d5295fb (28 October 2026)";
const CONTENT_W = 9638; // A4 with 2 cm margins, in DXA
const ACCENT = "1F6F8B";

// **bold** markup inside a string → TextRuns
function runs(text, opts = {}) {
  return text.split(/(\*\*[^*]+\*\*)/g).filter(Boolean).map((part) =>
    part.startsWith("**") ? new TextRun({ text: part.slice(2, -2), bold: true, ...opts }) : new TextRun({ text: part, ...opts }));
}
const P = (text, opts = {}) => new Paragraph({ children: runs(text), spacing: { after: 120 }, ...opts });
const H1 = (text) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(text)] });
const H2 = (text) => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun(text)] });
const H3 = (text) => new Paragraph({ heading: HeadingLevel.HEADING_3, children: [new TextRun(text)] });
const bullet = (text, level = 0) => new Paragraph({ numbering: { reference: "bullets", level }, children: runs(text),
  spacing: { after: 60 } });
let listId = 0;
let lastRef = null;
function numbered(items, cont = false) {
  // cont = true continues the previous numbered list (after a code line, for example)
  const ref = cont && lastRef ? lastRef : `num${listId++}`;
  if (ref !== lastRef) {
    numberingConfigs.push({ reference: ref, levels: [{ level: 0, format: LevelFormat.DECIMAL, text: "%1.",
      alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 540, hanging: 360 } } } }] });
  }
  lastRef = ref;
  return items.map((t) => new Paragraph({ numbering: { reference: ref, level: 0 }, children: runs(t), spacing: { after: 60 } }));
}
const code = (text) => new Paragraph({ children: [new TextRun({ text, font: "Consolas", size: 19 })],
  shading: { type: ShadingType.CLEAR, color: "auto", fill: "F2F4F5" }, spacing: { after: 80 }, indent: { left: 240 } });

const border = { style: BorderStyle.SINGLE, size: 4, color: "B8C4CC" };
const borders = { top: border, bottom: border, left: border, right: border };
function table(headers, rows, fractions) {
  const widths = fractions.map((f) => Math.round(f * CONTENT_W));
  widths[widths.length - 1] = CONTENT_W - widths.slice(0, -1).reduce((a, b) => a + b, 0);
  const cell = (text, i, head) => new TableCell({
    borders, width: { size: widths[i], type: WidthType.DXA },
    shading: head ? { fill: "DCEBF0", type: ShadingType.CLEAR, color: "auto" } : undefined,
    margins: { top: 60, bottom: 60, left: 100, right: 100 },
    children: String(text).split("\n").map((line) => new Paragraph({ children: runs(line, { size: 19, bold: head || undefined }) })),
  });
  return new Table({
    width: { size: CONTENT_W, type: WidthType.DXA }, columnWidths: widths,
    rows: [new TableRow({ tableHeader: true, children: headers.map((h, i) => cell(h, i, true)) }),
      ...rows.map((r) => new TableRow({ children: r.map((c, i) => cell(c, i, false)) }))],
  });
}
const gap = () => new Paragraph({ children: [], spacing: { after: 80 } });

const numberingConfigs = [
  { reference: "bullets", levels: [
    { level: 0, format: LevelFormat.BULLET, text: "•", alignment: AlignmentType.LEFT,
      style: { paragraph: { indent: { left: 540, hanging: 300 } } } },
    { level: 1, format: LevelFormat.BULLET, text: "–", alignment: AlignmentType.LEFT,
      style: { paragraph: { indent: { left: 1000, hanging: 300 } } } }] },
];

const body = [];
const add = (...x) => body.push(...x.flat());

// ---------------------------------------------------------------- title
add(new Paragraph({ alignment: AlignmentType.LEFT, spacing: { before: 1200, after: 120 },
  children: [new TextRun({ text: "JILFEMA", bold: true, size: 64, color: ACCENT })] }));
add(new Paragraph({ spacing: { after: 360 }, children: [new TextRun({ text:
  "How to validate the software and use it for data analysis in scientific publications", size: 32 })] }));
add(P(`Software version covered: **${VERSION}** (GitHub repository umoroye7-a11y/chemstat).`));
add(P("Audience: the analyst who will use JILFEMA for research data (statistics, calibration, design of experiments, " +
  "ecotoxicology, water quality and LC-MS data) and wants results that reviewers, supervisors and auditors can trust."));
add(P("**In short.** JILFEMA is research software. Before using it for results you publish, (1) freeze a version, " +
  "(2) run its built-in verification tests, (3) cross-check a sample of your own results with an independent, " +
  "established program, (4) keep the records, and (5) describe and cite it properly. This guide gives each step " +
  "in detail, with acceptance criteria and templates."));
add(new Paragraph({ children: [new PageBreak()] }));
add(new TableOfContents("Contents", { hyperlink: true, headingStyleRange: "1-2" }));
add(new Paragraph({ children: [new PageBreak()] }));

// ---------------------------------------------------------------- 1
add(H1("1. What validation means here"));
add(P("Software validation is documented evidence that a program does what it is intended to do, for the way you " +
  "use it. For research software this is usually done as three levels, adapted from computerised-system " +
  "validation (OECD GLP Advisory Document No. 17; GAMP 5):"));
add(table(["Level", "Question it answers", "How, for JILFEMA"], [
  ["Installation (IQ)", "Is the right version installed correctly on my computer?", "Step 1: version, environment and checksum records"],
  ["Operation (OQ)", "Do the calculations give the correct answers on known reference data?", "Step 2: built-in tests against R packages, statistical tables and exact solutions"],
  ["Performance (PQ)", "Does it give correct results on my data, used my way?", "Steps 3–4: cross-checks of your own data with independent software"],
], [0.18, 0.40, 0.42]));
add(gap());
add(P("For academic publications, IQ + OQ + a documented PQ cross-check of the analyses you report is good practice " +
  "and is what reviewers can reasonably ask for. Regulated work (GLP, GMP, ISO/IEC 17025 accredited methods) needs " +
  "more — see Section 9."));

// ---------------------------------------------------------------- 2
add(H1("2. Checklist"));
add(table(["#", "Step", "Evidence to keep", "Done"], [
  ["1", "Freeze and record the version (IQ)", "Version + commit, environment.txt, SHA-256 of the zip", "☐"],
  ["2", "Run the built-in verification tests (OQ)", "Test output saved as text/PDF", "☐"],
  ["3", "Cross-check your own results with independent software (PQ)", "Comparison table with differences and acceptance criteria", "☐"],
  ["4", "Module-specific checks for the analyses you publish", "Filled checklists (Section 6)", "☐"],
  ["5", "Data integrity: raw data, settings and outputs kept together", "Project folder with raw data, exported reports, settings", "☐"],
  ["6", "Report and cite correctly", "Methods text, software citation, code/data availability statement", "☐"],
  ["7", "Re-verify after every update", "New test output; change note", "☐"],
], [0.05, 0.42, 0.45, 0.08]));

// ---------------------------------------------------------------- 3
add(H1("3. Step 1 — Freeze and record the version (installation qualification)"));
add(P("Results must be reproducible with exactly the software that produced them. Use **one fixed version for a whole " +
  "study** and do not update it halfway."));
add(...numbered([
  "Download the release you will use (the zip of the main branch, or a tagged release) and keep the zip in the project archive.",
  "Record its checksum. Windows PowerShell: **Get-FileHash JILFEMA.zip -Algorithm SHA256** — copy the hash into your records.",
  "Record the software version: the commit shown on GitHub (e.g. d5295fb) and the date.",
  "Record the Python environment. In the JILFEMA folder run the command below and keep **environment.txt** with the project:",
]));
add(code(".venv\\Scripts\\python -m pip freeze > environment.txt"));
add(code(".venv\\Scripts\\python --version >> environment.txt"));
add(...numbered([
  "Record the computer: operating system and version, and for LC-MS work the converter versions (ProteoWizard msconvert, ThermoRawFileParser) if used.",
  "Optional but recommended for a publication: create a GitHub **release** (e.g. v1.0) and archive it on **Zenodo** to obtain a DOI that you cite (Section 8).",
], true));
add(P("Reference environment used for the built-in verification of this version: Python 3.13.16, NumPy 2.5.3, SciPy 1.18.1, " +
  "pandas 3.0.5, statsmodels 0.15.0, scikit-learn 1.9.1, Streamlit 1.66.1, Plotly 7.1.0. Other versions are fine " +
  "as long as the tests in Step 2 pass on your computer."));

// ---------------------------------------------------------------- 4
add(H1("4. Step 2 — Run the built-in verification tests (operational qualification)"));
add(P("JILFEMA ships with tests that compare its calculations with published reference results. Run them on **your** " +
  "computer, with **your** installation, and keep the output."));
add(...numbered([
  "Open a Command Prompt in the JILFEMA folder (Shift + right-click in the folder → Open in Terminal).",
  "Run the three test files:",
]));
add(code(".venv\\Scripts\\python tests\\test_ecotox_validation.py"));
add(code(".venv\\Scripts\\python tests\\test_ms_tools.py"));
add(code(".venv\\Scripts\\python tests\\test_tablet.py"));
add(code(".venv\\Scripts\\python tests\\test_seq.py"));
add(code(".venv\\Scripts\\python tests\\test_models.py"));
add(code(".venv\\Scripts\\python tests\\test_power.py"));
add(code(".venv\\Scripts\\python tests\\test_batch.py"));
add(code(".venv\\Scripts\\python tests\\test_project.py"));
add(code(".venv\\Scripts\\python tests\\test_ai.py"));
add(code(".venv\\Scripts\\python tests\\test_explain.py"));
add(code(".venv\\Scripts\\python tests\\test_setup.py"));
add(code(".venv\\Scripts\\python tests\\test_features.py"));
add(code(".venv\\Scripts\\python tests\\test_uncertainty.py"));
add(code(".venv\\Scripts\\python tests\\test_pt.py"));
add(code(".venv\\Scripts\\python tests\\test_survival.py"));
add(code(".venv\\Scripts\\python tests\\test_instruments.py"));
add(code(".venv\\Scripts\\python tests\\test_spatial.py"));
add(code(".venv\\Scripts\\python tests\\test_plotkit.py"));
add(code(".venv\\Scripts\\python tests\\test_i18n.py"));
add(code(".venv\\Scripts\\python tests\\test_quant.py"));
add(code(".venv\\Scripts\\python tests\\test_large_files.py"));
add(code(".venv\\Scripts\\python tests\\test_inhouse.py"));
add(code(".venv\\Scripts\\python tests\\test_eicprint.py"));
add(P("(Or run every test at once: for %f in (tests\\test_*.py) do .venv\\Scripts\\python %f — on a Mac or Linux: for f in tests/test_*.py; do python3 $f; done.)"));
add(...numbered([
  "Every line must read **passed: …**. Any error message means the installation does not reproduce the reference results — do not use it for publication until resolved.",
  "Save the output (copy into a text file, or print to PDF) with the date and your initials.",
], true));
add(H2("4.1 What the tests verify"));
add(table(["Area", "Reference", "Result of this version"], [
  ["Dose-response, 4-parameter log-logistic (ryegrass data)", "R package drc (Ritz et al. 2015): b 2.982, c 0.481, d 7.793, EC50 3.058; SEs 0.465, 0.212, 0.189, 0.186", "Estimates and SEs equal to 4–5 digits"],
  ["Quantal dose-response LL.2 / probit (finney71 data)", "R drc (EC50 4.83) and binomial GLM (statsmodels)", "Equal to 5 digits"],
  ["Williams test critical values", "Williams (1971) table: 1.645, 1.716, 1.739, 1.750", "Within ±0.012 (Monte-Carlo)"],
  ["Dunnett critical value", "Dunnett (1955) table: 2.30 (4 groups, df 20)", "Within ±0.01"],
  ["NOEC/LOEC on OECD 54 trout data", "PMCMRplus trout data set", "NOEC 10, LOEC 25 with Dunnett, Williams and Jonckheere"],
  ["Species sensitivity distributions (CCME boron, 28 species)", "R package ssdtools: HC5 per distribution, AICc weights, model-averaged HC5 1.2568", "Equal to 4–5 digits"],
  ["Aldenberg–Jaworska factor", "Theoretical limit 1.645 for large n", "Within ±0.01"],
  ["Spectral entropy similarity", "Python package ms_entropy (Li et al. 2021)", "Equal to 3×10⁻⁷ with identical inputs"],
  ["Kendrick mass defect", "PFCA C4–C10 [M−H]⁻ (PFOA 412.9664) share one CF₂-KMD", "Spread 0.000 mDa; one series found"],
  ["Isotope pattern", "Caffeine [M+H]⁺ M+1 from IUPAC abundances (10.30 %)", "10.31 %"],
  ["Fragment formulas", "Caffeine fragments C₆H₈N₃O⁺, C₅H₈N₃⁺, C₄H₇N₂⁺", "Correct formulas, errors ≤ 0.03 mDa"],
  ["Peak integration", "Exact area of a Gaussian peak (h·w·√π)", "Relative error < 10⁻⁴"],
  ["Fragment co-elution (simulated MSᴱ)", "Known co-eluting fragments", "r > 0.99, all flagged as co-eluting"],
  ["Direct Waters .raw reading", "Synthetic folder; corrupted copy", "Correct folder read; corrupted folder refused by the TIC check"],
  ["Neighbour-joining tree", "Additive 5-taxon distance matrix (Saitou & Nei procedure): branch lengths 2, 3, 4, 2, 1", "Exact tree and branch lengths"],
  ["Distance models (sequences)", "p, Jukes-Cantor and Kimura 2-parameter formulas (10 transitions, 5 transversions in 100 sites)", "Equal to machine precision"],
  ["Phylogenetic tree from sequences", "Sequences simulated along a known 7-taxon tree (K2P model)", "Known tree recovered in every seed tested; bootstrap support ≥ 90 %"],
  ["Poisson and binomial GLMs", "R glm (Dobson example: deviance 5.129, AIC 56.76) and MASS budworm (−2.9935, 0.1750, 0.9060, 0.3529)", "Equal to 4–6 digits"],
  ["Linear mixed models", "R lme4 on dietox (REML): 15.7235, 6.9425, variances 40.39 and 11.37; random slope 19.50 / 0.416", "Equal to 3–4 digits"],
  ["Sample size and power", "G*Power 3.1: 64, 34, 159, 170, 85 for the standard examples", "Equal"],
  ["Batch analyses", "The single-analysis fits; hand calculation of calibration and LOD", "Equal"],
  ["Project files", "Save and reopen: data (all column types), settings, report tables; damaged or foreign files", "Identical round trip; bad files refused"],
  ["JILFEMA AI wiring", "Prompt contents, checksum refusal of a wrong model file, HTTPS-only hosts, context limit", "As specified (answer quality is checked by hand, Section 6.10)"],
  ["Little's MCAR test and missing-data patterns", "R naniar::mcar_test and mice::md.pattern on R's airquality data (χ² 35.1, df 14, p 0.00142; 111/35/5/2 rows)", "Equal"],
  ["Rubin's rules (multiple imputation)", "Hand calculation (Rubin 1987; Barnard & Rubin 1999 degrees of freedom)", "Equal"],
  ["Diversity (alpha, Bray-Curtis, PCoA, PERMANOVA)", "Python package scikit-bio 0.7.4", "Equal to 9–10 digits"],
  ["NJ and UPGMA implementations", "Biopython neighbour joining; SciPy average linkage", "Equal to 10⁻⁹"],
  ["Measurement uncertainty (GUM budget, Monte Carlo)", "Eurachem/CITAC CG4 Example A1 (calibration standard): c 1002.7 mg/L, u_c 0.86 mg/L, U 1.7 mg/L; JCGM 101", "Equal (u_c 0.864); Monte Carlo agrees within 0.5 %"],
  ["Proficiency testing (ISO 13528)", "Algorithm A defining equations; consistency with mean and SD for normal data (20 000 values)", "Fixed point to 10⁻⁵; mean and SD within 0.05"],
  ["Precision experiments (ISO 5725-2)", "Critical values: Mandel h (p 8) 1.75 / 2.06, k (p 8, n 2) 1.88 / 2.26, Cochran (p 12, n 3) 0.392 / 0.475", "Equal"],
  ["Survival (Kaplan-Meier, log-rank)", "SciPy 1.15 stats.ecdf and stats.logrank", "Equal to machine precision"],
  ["GUTS-RED (SD and IT)", "Survival data simulated from known parameters (EFSA 2018 model equations)", "Parameters recovered within about 25 % (median 5–10 %)"],
  ["Non-target feature detection and alignment", "Simulated 12-run LC-HRMS study with 40 known compounds, noise, blanks, QCs and a 0.45 min retention-time drift", "All 40 compounds found once; areas 95–97 % of the truth; QC RSD median 7 %; 13–14 of 14 true group differences with ≤ 1 false positive"],
  ["Instrument file readers", "Files laid out as Tecan, BMG, SoftMax, Agilent ICP-MS and GC-MS quantitation exports (synthetic)", "Every plate and value read exactly; headers joined; below-limit entries kept or emptied"],
  ["Spatial statistics", "PySAL esda 2.10 / libpysal 4.15: Moran's I 0.70519, z 11.62 (normality) and 11.78 (randomisation); local Moran and Gi* per site; distance-band and k-nearest weights", "Equal to 10⁻⁹–10⁻¹⁵"],
  ["Statistics on charts", "pingouin (Games-Howell), statsmodels (Welch ANOVA), scikit-posthocs (Dunn, Holm), R p.adjust (Holm, BH), ggplot2 default colours", "Equal to 6 digits or exactly"],
  ["Quantitation batch: calibration", "statsmodels WLS (no weighting, 1/x, 1/x²), OLS through zero, exact quadratic", "Equal to 10⁻⁹"],
  ["Quantitation batch: peaks and concentrations", "Simulated batch of 160 mzML files (7 standards, QCs, blanks, 148 samples × 50 compounds + 2 internal standards) with known concentrations", "Median error 4.4 % (95 % within 12.7 %); QC accuracy 99 ± 7 %; 1 of 4 878 present compounds missed; 160 files read in 32 s (3 processes)"],
  ["MRM / SIR in the quantitation batch", "Simulated triple-quad batch with quantifier and qualifier transitions; a SIM channel", "R² ≥ 0.99, median error < 8 %, no ion-ratio flags on real peaks"],
  ["Peak models and baselines", "Exact areas of Gaussian and exponentially modified Gaussian peaks; two peaks in one window; constant offset", "Gaussian fit within 0.5 %, EMG within 3 % (R² > 0.99); peak choice and baselines as specified"],
  ["Saved batches", "Project saved and reopened: traces, manual integrations, excluded standards, model and IS choices", "Identical concentrations"],
  ["In-house library", "Simulated standards with DDA and MSᴱ fragment scans and an interfering ion", "DDA spectrum as measured; MSᴱ spectrum without the interfering ion; level 1 in annotation"],
  ["Peak shape (USP <621>)", "Gaussian peak σ 0.03 min (theoretical FWHM, W0.05, plates, tailing 1); EMG tailing peak; two Gaussians 0.15 and 0.25 min apart", "FWHM within 0.5 %, plates within 1 %, tailing 1.00; EMG tailing > 1.2; resolution within 5 % of 1.18 Δt/(W½₁+W½₂)"],
  ["Mass accuracy of peaks", "Simulated scans with +2 ppm bias and 3 ppm scan noise; simulated batch with 2 ppm scan noise", "Peak error within 1.5 ppm of the bias; batch median |error| < 2 ppm, > 95 % within ±5 ppm"],
  ["m/z recalibration", "25 reference ions with a known error depending on m/z and RT (+0.2 ppm noise) and one wrong reference; simulated non-target study with six known compounds", "Wrong reference dropped; RMS 0.2 ppm after correction (leave-one-out < 0.5 ppm); study 1.99 → 0.18 ppm"],
  ["Retention-time prediction", "30 standards; LOWESS projection of a known curved relation", "Cross-validated RMSE 0.45 min (logP), saved and reopened models give identical predictions; projection error < 0.2 min"],
  ["Ion identity", "Simulated 12-run study with [M+H]⁺/[M+Na]⁺ pairs and ¹³C isotopes of 40 compounds", "6 of 7 sodium adducts and ≥ 90 % of isotopes grouped with the right neutral mass (± 2 mDa); peak-shape r > 0.99"],
  ["Molecular network", "Synthetic MS/MS of a parent, its hydroxylated product (+15.995) and an unrelated compound; 30 near-identical spectra", "Only parent–product linked (6 matched fragments, Δm/z 15.995); top-k and cluster-size limits respected"],
  ["Comparison with other software", "MZmine-style export of 40 of 50 features with areas × 2; XCMS seconds; vendor concentration report", "40 matched, 10 and 1 unmatched; median ratio 2.0, r > 0.99; seconds converted; per-compound ratios exact"],
  ["QC drift and batch correction", "30 injections, intensity falling 40 % with a 30 % batch step, QC every 5th, 4 % noise", "QC RSD 34 % → 2 %; sample RSD 31 % → 5 % (true noise 4 %)"],
  ["Moderated t-test (limma method)", "20 000 variances from a known scaled-inverse-χ² prior (s₀² 0.25, d₀ 6); 2000 features with 3 replicates", "Prior recovered (0.253, 6.2); 3× the power of Student's t at p < 0.01 with ≈ 1 % false positives"],
  ["PLS-DA / OPLS-DA", "Two groups with 5 informative of 30 features; pure noise", "OPLS (1+1) R²Y equal to PLS (2 components) to 10⁻⁹; informative features top the VIP; noise: Q² < 0, permutation p > 0.1"],
  ["Precursor purity, automatic settings, run quality", "Constructed isolation window; simulated QC (2 ppm, σ 0.025–0.05 min); a truncated run", "Purity exact; mass deviation 1.9 ppm, FWHM 0.084 min; truncated run flagged, no others"],
  ["Wavelet peak picking", "Simulated 12-run study; 20 noisy traces (exponential + normal noise) with one true peak", "40 of 40 compounds found; about 70 % fewer false peaks than local maxima in noise (but 28 % of very weak peaks missed)"],
  ["Missing-value imputation", "120 correlated features × 20 samples with values missing at random (8 %), below a detection limit (10 %) or both", "Random forest < kNN < half minimum for random gaps; half minimum best below the detection limit; mixed method best when both occur"],
  ["notame QC metrics and spline drift", "Simulated sequence with biological variation and drift; one feature with erratic QCs", "RSD and D-ratio equal to their definitions; > 90 % of features pass; the erratic feature flagged; spline correction QC RSD > 10 % → < 5 %"],
  ["MassQL search", "Constructed scans with CF₃⁻/C₂F₅⁻ fragments, a 176.0321 loss and a chlorine M+2 pattern", "Exactly the right scans found for each query; intensity and RT conditions respected"],
  ["Combining feature tables", "300 features; second table with 85 % of them, +3 ppm, curved RT map (0.5 + 0.8t + 0.02t²), scaled areas, 20 extra features", "> 95 % matched correctly, < 3 % wrong; RT map error < 0.1 min"],
  ["PQN, glog, outliers, feature selection", "Known dilution factors with large changes in one sample; an odd sample; 3 informative of 60 features", "Dilution factors within 6 %; outlier flagged; both methods rank the 3 features first (accuracy > 80 %); noise near chance"],
  ["Structure similarity, retention index, consensus, MassBank", "Triazines vs diclofenac; alkanes C10–C12; three replicate spectra; MassBank records in a zip", "Triazines clustered together; RI exact (1000/1050/1150, Kováts geometric mean 1050); noise peaks removed; records imported and found by library search (score > 0.95)"],
  ["Confirming ions", "Simulated batch with two confirming ions (isotope, fragment) for two compounds at known ratios", "Ratios recovered (0.17 / 0.25 and 0.64 / 0.40, within 3 %); all standards ✓"],
  ["QA/QC rules", "Constructed batch with carry-over (1.6 %), a contaminated blank, a duplicate pair (RPD 37 %), a spike (90 % recovery), a failing QC and R² 0.98", "Every rule gives the expected pass/fail and value; exceedances, group totals and 1:5 dilution exact"],
  ["Method comparison", "Data without slopes below −1 (Passing–Bablok = Theil–Sen); orthogonal regression by SVD; statsmodels TOST", "Equal to 10⁻⁹–10⁻¹²; cusum test detects a curved relation"],
  ["Calibration types", "Standards with known response factors; curved responses; offset data", "Mean RF and its RSD exact; point-to-point inverse exact; origin point added; every model gives QC accuracy within ±25 %"],
  ["200-injection batch", "200 simulated mzML files (7 standards, 2 blanks, 3 QCs, 188 samples × 50 compounds + 2 IS)", "Read in 35 s with 3 processes, no errors; median error 4.3 % (95 % within 13 %); 450 MB memory; saved batch 2.3 MB"],
  ["Sample lists and vendor results", "MassLynx, Xcalibur and MassHunter list exports; TargetLynx and MassHunter result exports", "Types, levels, names and dilutions matched by file name; results read per compound and compared"],
  ["Target screening", "Simulated batch with compounds present or absent in each sample", "Every compound present above 0.3 µg/L identified, none of the absent ones; isotope and confirming-ion checks confirm the standards"],
  ["Online look-ups and updates", "Mocked PubChem, CompTox and release answers (no network in the tests)", "Only formulas/masses sent; off by default; unapproved sites refused; API key not written to the log; update refused on a wrong checksum or unsafe path"],
  ["Large files read in parallel", "Four threads reading one indexed mzML file; a damaged scan", "No wrong reads; clear message for the damaged scan"],
  ["Internal standard per injection and compound", "Hand-built cases: sample-list, override table, no correction, comparison of internal standards", "As specified; each internal standard gets its own calibration"],
  ["Scan selection and acquisition events", "Runs with two MS1 functions, MSᴱ high energy and DDA product ions; Thermo filters, Agilent All Ions energies, polarity switching", "Each compound extracted from its own scans; events numbered as functions"],
  ["Retention-time prediction", "QSRR from 2D descriptors trained on your own standards only; no transfer to other columns without new standards (except projection)", "Report RMSE and domain; confirm with standards"],
  ["Online look-ups", "Depend on the services being available and their current contents; GNPS spectrum search via its web page; MassBank API format may change", "Save the candidate tables; check the online log"],
  ["Feature annotation", "Simulated runs with known compounds; library built from a known MS/MS spectrum", "Correct compound first, mass error < 3 ppm, isotope ratio within 0.03, level 2a with the library match"],
  ["Large non-target studies", "160 mzML files read from a folder in parallel; the same files processed one by one", "Identical features; 52 features from 51 ions in 58 s"],
  ["Languages", "The same analysis run in English, French, Arabic and Yorùbá", "Identical results; every built-in file covers the reference texts"],
  ["Trend statistics (water quality)", "pymannkendall package", "Mann-Kendall and Sen slope equal to 10⁻¹⁶ (checked during development)"],
], [0.30, 0.42, 0.28]));

// ---------------------------------------------------------------- 5
add(H1("5. Step 3 — Cross-check your own data with independent software (performance qualification)"));
add(P("The built-in tests prove the calculations are right on reference data. A cross-check on **your own data** " +
  "proves that the way you use JILFEMA (settings, file types, integration windows) gives the same answers as an " +
  "established program. Do it once per type of analysis you publish, before the main data analysis."));
add(H2("5.1 Procedure"));
add(...numbered([
  "Choose a representative subset: e.g. one calibration curve, 3–5 samples, one dose-response test, 10 LC-MS features or MRM transitions.",
  "Analyse it in JILFEMA and export the result tables (Excel/CSV) and the report (Word/PDF/HTML).",
  "Analyse the same data with the independent program in the table below, with the same settings (model, weighting, tolerance, integration window).",
  "Tabulate both results side by side with the difference (absolute and %). Use the template in Appendix A.",
  "Compare with the acceptance criteria. If a difference exceeds them, find the cause (usually a different setting) before going on.",
  "Sign and date the comparison and keep it with the project.",
]));
add(H2("5.2 Reference software and acceptance criteria"));
add(table(["Analysis in JILFEMA", "Independent reference", "Suggested acceptance criterion"], [
  ["Descriptive statistics, t-tests, ANOVA, regression", "R (base stats), Excel (Analysis ToolPak, LINEST), GraphPad Prism", "Identical to the reported digits (relative difference < 10⁻⁶)"],
  ["Calibration: slope, intercept, R², LOD/LOQ, weighting", "Excel LINEST / R lm(); weighted: R lm(weights =)", "Identical coefficients; LOD/LOQ identical for the same formula"],
  ["Design of experiments: model coefficients, ANOVA, desirability", "R (rsm, DoE.base), Minitab, MODDE, Design-Expert", "Coefficients and p-values identical for the same model terms and coding"],
  ["Multivariate: PCA, PLS", "R (prcomp, pls), SIMCA, scikit-learn", "Explained variance identical; scores/loadings identical up to sign"],
  ["Kinetics: DT50, k", "R (mkin, nls), CAKE (FOCUS kinetics)", "DT50 within 0.1 %"],
  ["Dose-response: EC10/EC50, CIs", "R drc, GraphPad Prism, ToxRat", "EC values within 1 %; CIs within 5 % (CI methods differ — state which)"],
  ["NOEC/LOEC", "R PMCMRplus/multcomp, ToxRat", "Same NOEC and LOEC"],
  ["SSD, HC5", "R ssdtools, Shiny app ssdtools, CADDIS SSD Generator", "HC5 within 1 %; bootstrap CIs within 10 %"],
  ["Water quality: Mann-Kendall, Sen slope", "R trend / EnvStats, pymannkendall", "Identical S, p and slope"],
  ["LC-MS: m/z, XIC, mass accuracy", "MassLynx/UNIFI, MassHunter, MZmine, MS-DIAL, Skyline", "m/z within 0.1 mDa of the same spectrum; XIC apex RT within one scan"],
  ["MRM/SIR peak areas", "TargetLynx, MassHunter Quant, Skyline", "Areas within 5 % for well-shaped peaks (integration algorithms differ); ion ratios within 10 % relative"],
  ["Formula/fragment annotation", "SIRIUS, MassLynx elemental composition, ChemCalc", "Same candidate formulas within the tolerance"],
  ["Spectral similarity", "ms_entropy, matchms, MS-DIAL", "Entropy similarity within 0.01"],
], [0.32, 0.35, 0.33]));

// ---------------------------------------------------------------- 6
add(H1("6. Step 4 — Module-specific checks"));
add(H2("6.1 Calibration and method validation"));
add(bullet("Follow ICH Q2(R2), Eurachem \u201cThe Fitness for Purpose of Analytical Methods\u201d or SANTE/11312/2021 (residues) for the validation design; JILFEMA does the calculations."));
add(bullet("Check residual plots and the lack-of-fit / Mandel test before accepting a linear model; justify weighting (1/x, 1/x²) from the residual pattern."));
add(bullet("Report how LOD/LOQ were calculated (from the calibration standard error, or from blanks); the method must match your guideline."));
add(H2("6.2 Design of experiments"));
add(bullet("Record the design (type, factors, levels, coding, randomisation, blocks) exported from JILFEMA together with the measured responses."));
add(bullet("Check model adequacy: lack of fit, R² vs Q² / adjusted R², residuals; keep the full ANOVA table."));
add(H2("6.3 Ecotoxicology"));
add(bullet("Follow OECD 54 (2006) for statistics, and the test guideline (OECD 201, 202, 203, 210, 211 …) for validity criteria (control growth, mortality)."));
add(bullet("Report the model chosen, why (AIC, lack-of-fit p), ECx with 95 % CI and the CI method (log or linear delta, or bootstrap)."));
add(bullet("Prefer EC10 over NOEC; if NOEC is reported, give the test used and the minimum detectable difference (MDD %)."));
add(bullet("SSD: state the distributions, model averaging (AICc) or the single distribution used, number of species and taxonomic groups, and the assessment factor."));
add(bullet("EQS: the built-in list is Directive 2013/39/EU. **Check every value you use against the current Official Journal** (a 2025 revision adds and changes substances) and record the source."));
add(bullet("**96-well plate tests:** keep the plate map (pipetting list and, for randomised layouts, the random seed) with the raw data. Before analysing, compare the layout picture with what was pipetted. Check the plate-quality table (control CV, edge effect, row/column gradients, outliers, Z′ with a positive control) and record any wells you exclude and why."));
add(bullet("Cross-check one plate by hand: download **the organised data (Excel)**, calculate the blank-corrected responses (and growth rates) in Excel, and compare them with JILFEMA's **Wells** sheet: they must agree exactly."));
add(bullet("Fate and toxicity predictions (EPI Suite-style) are screening estimates: report them as predicted, with the method (Crippen log Kow, ESOL solubility, Sabljic Koc, Meylan BCF, EU TGD narcosis QSARs, Boethling biodegradation rules) and prefer measured values, which the page lets you type in. Narcosis QSARs give the minimum (baseline) toxicity; for hormones (EE2, E2), pharmaceuticals and pesticides use measured chronic data — their effects can occur at ng/L. Ionised compounds: state whether log D was used."));
add(bullet("Compound property tables: pKa values are group estimates (± 1–2 units) unless replaced by measured or CompTox values; quantifier / qualifier ions from literature transitions or predictions must be confirmed with reference standards on your instrument before a method is validated."));
add(H2("6.4 Water quality"));
add(bullet("Record how values below the LOQ were handled (LOQ/2, LOQ, 0, excluded) and any dilution factors; state the date format detected."));
add(bullet("Trend tests need regular, independent samples; report the test (Mann-Kendall or seasonal Kendall), Sen slope with CI and the period."));
add(H2("6.5 LC-MS: raw data, identification, quantification"));
add(bullet("**Mass accuracy:** analyse a reference standard (e.g. leucine enkephalin or your target compounds) and confirm the mass error in JILFEMA equals the one in the vendor software (same spectrum)."));
add(bullet("**Direct Waters reading:** the first time you open your own runs, compare one run read directly with the same run converted by msconvert: same scan count, TIC trace, and m/z of 5 known ions within 0.1 mDa. JILFEMA already refuses functions whose intensities do not match the stored TIC — keep that check result (File summary)."));
add(bullet("Lock-mass correction: if your Waters data need it, convert with msconvert using the lock-mass option, or apply the correction in MassLynx first; record which."));
add(bullet("**Identification:** report confidence levels (Schymanski et al. 2014): level 1 needs a reference standard measured on the same system; level 2 a library/diagnostic match; level 3 tentative structure (e.g. ≥ 3 co-eluting fragments explained); level 4 formula; level 5 exact mass only."));
add(bullet("**Fragments of a peak:** keep the fragment table (correlation, apex shift, sub-formulas) and the overlay chart as evidence for each identification."));
add(bullet("**MRM/SIR quantification:** check integration visually for every peak; record the window and baseline; ion ratios against the standard within SANTE tolerance (±30 % relative); calibration in the Calibration module with the batch area table."));
add(bullet("**Formula and compound probabilities (Peak explorer):** the probabilities are relative to the candidates considered (element ranges, adducts, compound lists). Report the top formula with its mass error, isotope deviation and the share of fragments explained, not the probability alone. Verify the ranking once on 5–10 known compounds measured on your instrument; tolerances (mass, isotope intensity) must match your instrument's real performance."));
add(bullet("**Candidate compounds:** in-silico fragmentation (MetFrag-style) supports level 3 at most. Positional isomers often give the same fragments; separate them by retention time or a standard. Record the compound list and its version (e.g. PubChemLite release date)."));
add(bullet("**Transformation products:** predicted TPs are suspects. Report the rule set and scenario used, and confirm each TP found by MS/MS (level 3) or a standard (level 1). The rule likelihoods are expert priors, not measured probabilities; do not report them as probabilities of formation."));
add(bullet("Acquisition modes recognised automatically (MSᴱ, DDA, DIA, PRM/ToF-MRM, MRM, SIR) are labelled \"likely\" where inferred — confirm them against the instrument method."));

add(H2("6.6 Missing values and values below the limit"));
add(bullet("**Missing** (no measurement) and **below the limit** (<0.5, n.d.) are different. Report how many values of each kind each variable had (**🏠 Data → 🧩 Missing and below-LOQ values → Overview**)."));
add(bullet("Leaving out incomplete rows is unbiased only if values are missing for reasons unrelated to their size. If high or low values are more often missing (failed injections, saturated detector), say so and consider the effect."));
add(bullet("Below-limit values: report the method. ROS (several limits allowed; reliable up to about 80 % below the limit) or Kaplan-Meier (Helsel 2012) are preferred to substitution (LOQ/2), which is biased when many values are below the limit. Above 80 % below the limit, report the percentage above the limit instead of a mean. Write n.d. with its limit (<0.05) so it can be used."));
add(bullet("Filled-in values (iterative PCA, nearest neighbours, median) are estimates for multivariate exploration: report how many cells were filled and the method, and never report them as measurements. Check that the conclusions hold when the incomplete samples are left out instead."));
add(bullet("**Multiple imputation (MICE)** is preferred to leaving rows out when Little's test rejects MCAR (missingness depends on observed values) or when many rows are incomplete. Include in the imputation the variables related to the gaps, use enough imputations (at least the % of incomplete rows), check the convergence and observed-vs-imputed plots, and report pooled results (Rubin's rules) with the number of imputations and the method (chained equations, predictive mean matching). Multiple imputation assumes data are missing at random given the variables used; it cannot correct values that are missing because of their own size (e.g. above the calibration range) — treat those as censored. Predictive mean matching only reuses observed values: when the gaps lie mostly at one end of the range, estimates are pulled slightly toward the middle (in a simulation with 60 % of the upper half missing, the slope was 3 % too low and 87 % of 95 % intervals covered the true value). JILFEMA's implementation was compared with statsmodels' MICE on the same simulations and gave equal or better results."));
add(bullet("Cite: Helsel D.R. (2012) Statistics for Censored Environmental Data Using Minitab and R, 2nd ed., Wiley; Helsel & Cohn (1988) Water Resour. Res. 24:1997; Josse & Husson (2016) J. Stat. Softw. 70(1) (missMDA) if iterative PCA was used; for MICE: van Buuren & Groothuis-Oudshoorn (2011) J. Stat. Softw. 45(3) (mice), Little (1988) J. Am. Stat. Assoc. 83:1198, Rubin (1987) Multiple Imputation for Nonresponse in Surveys, Wiley, Barnard & Rubin (1999) Biometrika 86:948, van Buuren (2018) Flexible Imputation of Missing Data, 2nd ed., CRC Press."));

add(H2("6.7 Sequences and phylogenetic trees"));
add(bullet("Check the sequences first (**Sequences (load & check)**): trim primers and low-quality ends, and remove sequences with many ambiguous bases (N) or very different lengths before aligning."));
add(bullet("Look at the alignment view: badly aligned ends or a sequence in the reverse direction show as long gap blocks or very low identity. For many or very different sequences, install MAFFT and choose it; record the aligner and its version."));
add(bullet("Report the distance model (p, JC69, K2P), the tree method (NJ or UPGMA), the number of bootstrap replicates (≥ 500 for publication; 70 % is the usual threshold for a well-supported branch) and how the tree was rooted (outgroup or midpoint)."));
add(bullet("UPGMA assumes the same rate of change in every lineage; prefer neighbour joining unless you have a reason. For publication trees of distant taxa, export the alignment (FASTA) and confirm the topology with a maximum-likelihood program (IQ-TREE, RAxML-NG or MEGA); JILFEMA's distance trees are best used for identification and overviews."));
add(bullet("Identification: % identity against your reference set depends on that set; report its source and version (e.g. SILVA 138.1). The 16S thresholds of 98.7 % (species) and 94.5 % (genus) are guides (Yarza et al. 2014), not proof; closely related species can share identical 16S sequences."));
add(bullet("Heat maps of data tables: state the transformation (log, relative abundance, z-score, CLR), the distance and the linkage. Use CLR or relative abundance for compositional data (OTU/ASV counts) so that sequencing depth does not drive the clustering."));
add(bullet("Trees made in another program (**🌲 Draw a tree file**): cite that program and its model; JILFEMA only draws and re-roots the tree."));
add(bullet("Diversity: report whether samples were rarefied (and to what depth) or compared with rarefaction curves, the indices, the distance, the number of PERMANOVA permutations, and the PERMDISP result. A significant PERMANOVA together with a significant PERMDISP may reflect different spread rather than different composition (Anderson 2006)."));
add(bullet("Deposit the sequences (GenBank/ENA accession numbers) and give the Newick file and the alignment in the Supporting Information."));

add(H2("6.8 Mixed models, GLMs and power"));
add(bullet("Use a mixed model whenever measurements are grouped (same flask, plate, animal or site measured repeatedly, or batches): analysing them as independent replicates is pseudo-replication and gives too small p-values. Report the fixed effects with CIs, the random-effect variances and the number of groups; with fewer than 5–6 groups the group variance is poorly estimated."));
add(bullet("For counts check the dispersion (Pearson χ²/df); if it is well above 1 use the negative binomial. Use an offset (log of area, volume or time) when sampling effort differs. Report rate or odds ratios with CIs."));
add(bullet("Report the power analysis with its inputs (effect size, SD or CV and its source, α, power). For NOEC designs report the MDD (OECD 2006). The EC50-precision simulation assumes normal residuals and the stated slope: treat it as a guide."));
add(H2("6.9 Projects, templates and batch runs"));
add(bullet("Keep the .jilfema project file with the raw data for every analysis you report; it records the settings and the activity log, and the data checksum shows whether the data were changed."));
add(bullet("Templates and batch runs apply the same settings to every group: look at every fitted curve or calibration line in the batch chart and exclude groups that do not fit, with a documented reason."));
add(bullet("The methods paragraph is a draft built from what was used; check every statement and add the experimental details."));

add(H2("6.10 JILFEMA AI (local language model)"));
add(bullet("Before using the AI for advice, ask it 5–10 questions whose answers you know (e.g. which test for three groups, how LOD is calculated, where the NOEC test is) and note how often it is right; prefer the larger model for method advice."));
add(bullet("Treat its answers as suggestions. Every number, method and menu path must be confirmed in the module, the help source shown under the answer and the guideline. Do not cite the AI as a source."));
add(bullet("Record the model name and version (shown in the AI box) if AI suggestions influenced an analysis choice. The model file's SHA-256 checksum is in ~/.jilfema/models/…/verified.txt and in the download log."));

add(H2("6.11 Measurement uncertainty, proficiency tests and interlaboratory studies"));
add(bullet("Top-down (Nordtest): u(Rw) must come from a control sample run over a long period (at least 6–12 months, different analysts, calibrations and reagent batches), not from one day's repeats. u(bias) needs at least 6 bias values (CRMs, spikes or PT rounds) at relevant levels; record which."));
add(bullet("Bottom-up (GUM): check the measurement model against the method's calculation; give the source of every uncertainty (certificate, tolerance, repeatability study) and its type. Correlated inputs are not handled: combine them into one input or use the top-down approach. Compare with the Monte Carlo result; if they differ much, report the Monte Carlo interval."));
add(bullet("Report U with its coverage factor and confidence level (k = 2, about 95 %), at the concentration levels where it was estimated, and how it was obtained (Nordtest or GUM)."));
add(bullet("Proficiency tests: state the assigned value (robust mean by Algorithm A, or reference value) and σ_pt and their source; use z′ when u(x_pt) > 0.3 σ_pt. Eₙ and ζ need realistic laboratory uncertainties. ISO 5725 precision experiments need at least 8 laboratories for a reliable s_R; remove outliers (Mandel, Cochran at 1 %) only with a technical reason."));
add(H2("6.12 Survival over time and GUTS"));
add(bullet("Kaplan-Meier treats deaths as happening at the observation time; with daily counts the LT50 is resolved to the observation interval. Report the log-rank test with the number of animals per group."));
add(bullet("GUTS-RED is fitted to constant exposure only (measured concentrations constant within ±20 %). Report the model (SD or IT, or both with their AIC), the parameters with CIs, the plot of observed vs predicted survival, and whether the background hazard was fitted or fixed. Use the openGUTS software or the R package morse for time-variable exposure profiles and for regulatory submissions."));
add(H2("6.13 Non-target screening (many samples)"));
add(bullet("Run blanks and pooled QC samples throughout the sequence; report the QC RSD distribution, the blank filter (fold change), the frequency filter, and how many features remained after each step."));
add(bullet("Check the retention-time correction (Quality tab) and look at the EIC overlay of every feature you report: gap-filled values are integrated from the raw data at the expected position and can be noise."));
add(bullet("Fold changes and p-values (volcano) are exploratory; report the Benjamini-Hochberg correction and confirm important features with targeted methods. Identification levels as in Section 6.5. Cross-check one study with MZmine or XCMS (same parameters) and compare the number of features and the areas of 10 known compounds."));
add(H2("6.14 Spatial analysis"));
add(bullet("Report the coordinate system, the neighbour definition (distance band in km, or k nearest) and why; results depend on it — repeat with a second definition and say whether the conclusions hold."));
add(bullet("Report Moran's I with its permutation p-value and the number of permutations; for hot spots (Gi*) report the confidence level and the false-discovery-rate correction. Hot spots are statistical clusters, not proof of a source; combine them with knowledge of the site."));
add(bullet("IDW surfaces show the pattern between sites and give no uncertainty; report the power and its cross-validation error, and do not read values far from the sites. For prediction with uncertainty use kriging (R gstat or sf)."));
add(H2("6.15 Charts with statistics (R-style options)"));
add(bullet("p-value brackets (ggpubr style) are as good as the test behind them: choose Welch t or Mann-Whitney by the data, prefer pre-planned comparisons (each group vs control) to all pairs, and report the adjustment (Holm, BH). The group statistics plot (ggbetweenstats style) states its test and effect size in the subtitle: copy them with the figure."));
add(bullet("When figures are combined in the panel composer, check every panel's axis titles and labels after combining."));
add(H2("6.16 Instrument files, explanations, setup from a request and languages"));
add(bullet("Instrument files: the first time you load an export from a new instrument or software version, compare 5–10 values with the instrument software (plate positions A1, A12, H1, H12; one sample per analyte) and check the joined column names and units."));
add(bullet("🧠 Explain and *🪄 I can set this up* help to read results and set up pages; they can misread a result or choose a setting you would not. Check every statement and setting; do not cite them as a source."));
add(bullet("Languages change only the texts on screen; results are identical. Machine translations (and the draft Hausa, Yorùbá and Igbo files) may be imprecise: when in doubt, switch to English. Report methods and results in the language of the publication from the English terms."));

add(H2("6.17 Quantitation batches (many compounds and samples)"));
add(bullet("Before the first real batch, process one batch in parallel with your vendor software (TargetLynx, TraceFinder / Xcalibur Quan, MassHunter Quant): compare the areas of 10 compounds in 5 injections (expect within a few %, integration rules differ), the calibration equations and the sample concentrations. Record the comparison."));
add(bullet("Check every calibration (Calibration summary: R², residuals, back-calculated accuracy of the standards within ±20 %), the internal-standard stability (50–150 %) and every flagged result (Peak review). Manual integrations are marked in the results and should be justified."));
add(bullet("Report the response (area or height), internal standards and how they were assigned, the calibration model, weighting and intercept, the calibration range, LOD/LOQ and the flag criteria (RT shift, ion ratio ±30 % per SANTE/11312/2021). Results above the highest standard need dilution and reinjection."));
add(bullet("Peak models (Gaussian, EMG) and baselines change areas: use the same settings for standards and samples, report them, and look at the fit R² of difficult peaks; results with several peaks in the window are flagged — check them in the compound view."));
add(bullet("In-house libraries: record the instrument, method and date in the library name; spectra from MSᴱ are cleaned by co-elution (r ≥ 0.8) and may still contain ions of perfectly co-eluting compounds. A level-1 identification needs the same standard measured on the same system — the RT and spectrum in the library provide exactly that."));
add(bullet("When the internal standard is changed for some injections, keep the override table with the batch (it is exported in the Excel workbook) and state why."));
add(bullet("Blank subtraction: decide before the batch which compounds and samples it applies to (e.g. compounds found in the procedural blank) and state it in the method. Report the blank level (the *Blank subtracted* column) next to every corrected result, and treat results flagged *≤ blank* as not detected. Subtracting from QCs changes their accuracy: subtract from QCs only when the QCs went through the same procedure as the samples."));
add(bullet("Calibrate with the ratio to an internal standard or the reference standard only: use the same choice for standards and samples of a compound, report it, and change it per injection only with a reason recorded."));
add(bullet("Calibration panels outside MS (cells from OD/fluorescence, photometric nutrients, plate readers): check the back-calculated standards (Accuracy %, 80–120 %), the range (results above the top standard need dilution) and, for OD or fluorescence, subtract the medium blank from the signal of every reading, standards included."));
add(bullet("Files with several acquisition functions: confirm in the function list that each compound uses the intended function (MS level, function number, precursor) and that the automatically found events match the instrument method."));

add(bullet("Internal standards chosen by relative recovery: use spiked and unspiked aliquots of the same sample in the same batch, report the recovery of the chosen internal standard for every compound and its RT distance, and prefer a structurally identical labelled standard whenever one exists."));
add(bullet("Wastewater-based epidemiology: report the flow and population data, the excretion fractions with their source and the assumption that compounds are stable in the sewer; compare consumption estimates from the parent and its metabolites, which should agree within their uncertainty."));
add(bullet("Values taken from the internet (PubChem, MassBank, CompTox) are listed with their source in the tables; check unusual values against the original record before publishing."));

add(H2("6.18 Mass accuracy, peak quality and retention-time prediction"));
add(bullet("Mass accuracy: check the 🎯 view after every batch. A systematic error (all peaks shifted) or a slope with m/z means the calibration of the instrument drifted: recalibrate the instrument or, for the data already acquired, use the recalibration with internal standards or lock-mass compounds and report it. A large spread or trend across one peak points to an interference or a saturated detector."));
add(bullet("Recalibration: use at least 3 references spread over the m/z range for the linear model (4 with RT); report the model, the references and the leave-one-out error. Do not use the compounds you want to identify as references."));
add(bullet("Peak quality: set the system-suitability limits of your method (e.g. tailing ≤ 2, resolution ≥ 1.5 for critical pairs) and check them in the standards before accepting a batch. Plate numbers use the retention time from injection (the hold-up time is not subtracted)."));
add(bullet("Retention-time prediction: train on at least 20 standards covering the RT range for ridge or random forest; check the cross-validated RMSE and the predicted-vs-measured chart. Use predictions only for compounds 'in domain'. A predicted RT is supporting evidence (level 3), never a confirmation; retrain after changing the column, mobile phase or gradient."));
add(bullet("Before relying on JILFEMA's non-target results, process one study also in MZmine or MS-DIAL and compare (⚖️ Compare with other software): most intense features should be found by both, with log-area correlation above 0.9; investigate features found by only one program. For quantitation, compare with the vendor report the same way."));
add(bullet("Ion identity and molecular networks are hypotheses: check the ion assignment of important features (co-elution in the Feature viewer) and treat network neighbours as candidates for related structures, not identifications."));
add(bullet("Online look-ups: record the date and services used (the online log lists them); database contents change, so save the candidate table with the results."));

// ---------------------------------------------------------------- 7
add(H1("7. Step 5 — Data integrity and record keeping"));
add(P("Follow the ALCOA+ principles: data must be Attributable, Legible, Contemporaneous, Original and Accurate, " +
  "plus Complete, Consistent, Enduring and Available."));
add(bullet("Keep **raw data unchanged** (vendor files, original spreadsheets). Work on copies; JILFEMA never modifies input files."));
add(bullet("Keep raw MS data on a local disk or network drive, not as cloud-only placeholders (OneDrive/Google Drive \"online only\" files cannot be read reliably)."));
add(bullet("For every analysis keep: input file, JILFEMA version, settings (they are listed in the exported report), result tables (Excel) and the report (Word/PDF/HTML)."));
add(bullet("Use the **Report** page: add each chart and table you rely on, add comments, and export Word/PDF; the report is your analysis record."));
add(bullet("Name files consistently (date_project_sample_analysis) and keep a short log of what was done and why."));
add(bullet("Back up the project folder (raw data, environment.txt, reports) in at least two places."));

// ---------------------------------------------------------------- 8
add(H1("8. Step 6 — Reporting and citing in a publication"));
add(H2("8.1 Make the software citable and available"));
add(...numbered([
  "Journals increasingly require code availability. The repository is private now; for publication either make the release public or deposit the exact version on **Zenodo** (zenodo.org, linked to GitHub) to get a DOI.",
  "Add a licence before publishing the code (e.g. MIT or Apache-2.0 for open source). Keep the existing credits to ssdtools (Apache-2.0) and the cited methods.",
  "Check with your institution (e.g. the UGent tech-transfer office) before choosing a licence if commercialisation is possible later.",
]));
add(H2("8.2 Example methods text"));
add(P("Adapt to the analyses you actually used:"));
add(new Paragraph({ shading: { type: ShadingType.CLEAR, color: "auto", fill: "F2F4F5" }, indent: { left: 240, right: 240 },
  spacing: { after: 160 }, children: runs("Data were analysed with JILFEMA version 1.0 (commit d5295fb; [DOI]), an open-source " +
  "Python application built on NumPy, SciPy, pandas, statsmodels and scikit-learn. Concentration-response data were fitted " +
  "with the four-parameter log-logistic model and EC10/EC50 values reported with 95 % confidence intervals (delta method on the " +
  "log scale); the implementation reproduces the R package drc (Ritz et al., 2015). NOEC/LOEC were determined with the step-down " +
  "Williams test (OECD, 2006). Species sensitivity distributions were fitted by maximum likelihood with AICc model averaging as in " +
  "ssdtools. LC-HRMS data were converted with ProteoWizard msconvert [version] (or read directly from the Waters .raw files); " +
  "extracted-ion chromatograms used a ±5 ppm window; candidate identifications were supported by ≥ 3 co-eluting fragment ions " +
  "(Pearson r ≥ 0.8) and reported with confidence levels according to Schymanski et al. (2014). Spectral similarity was scored with " +
  "the weighted spectral entropy (Li et al., 2021). The software was verified against reference results before use (verification " +
  "record available on request / in the Supporting Information).") }));
add(H2("8.3 What to cite"));
add(bullet("JILFEMA itself (version, commit/DOI, URL)."));
add(bullet("Core libraries: Python; Harris et al. 2020 (NumPy, Nature 585:357); Virtanen et al. 2020 (SciPy, Nat. Methods 17:261); McKinney 2010 (pandas); Seabold & Perktold 2010 (statsmodels); Pedregosa et al. 2011 (scikit-learn, JMLR 12:2825)."));
add(bullet("LC-MS: Levitsky et al. 2019 (pyteomics, J. Proteome Res. 18:709); Chambers et al. 2012 (ProteoWizard, Nat. Biotechnol. 30:918) if msconvert was used; Li et al. 2021 (spectral entropy, Nat. Methods 18:1524); Schymanski et al. 2014 (Environ. Sci. Technol. 48:2097)."));
add(bullet("Identification and TPs, if used: Kind & Fiehn 2007 (Seven Golden Rules, BMC Bioinformatics 8:105); Böcker & Dührkop 2016 (fragmentation trees, J. Cheminform. 8:5); Ruttkies et al. 2016 (MetFrag, J. Cheminform. 8:3); Schymanski et al. 2021 (PubChemLite, J. Cheminform. 13:19); Ridder & Wagener 2008 (SyGMa, ChemMedChem 3:821); Wicker et al. 2016 (enviPath, Nucleic Acids Res. 44:D502); Djoumbou-Feunang et al. 2019 (BioTransformer, J. Cheminform. 11:2); RDKit (www.rdkit.org)."));
add(bullet("Ecotoxicology: Ritz et al. 2015 (drc, PLoS ONE 10:e0146021); OECD 2006 (Series on Testing and Assessment No. 54); Aldenberg & Jaworska 2000 (Ecotoxicol. Environ. Saf. 46:1); ECHA 2008 Guidance R.10; Hernando et al. 2006 (Talanta 69:334)."));
add(bullet("Sequences and trees, if used: Cock et al. 2009 (Biopython, Bioinformatics 25:1422); Saitou & Nei 1987 (neighbour joining, Mol. Biol. Evol. 4:406); Kimura 1980 (J. Mol. Evol. 16:111); Felsenstein 1985 (bootstrap, Evolution 39:783); Gusfield 1993 (centre-star alignment, Bull. Math. Biol. 55:141); Yarza et al. 2014 (Nat. Rev. Microbiol. 12:635); Katoh & Standley 2013 (MAFFT, Mol. Biol. Evol. 30:772) if MAFFT was used; IQ-TREE: Minh et al. 2020 (Mol. Biol. Evol. 37:1530), Kalyaanamoorthy et al. 2017 (ModelFinder, Nat. Methods 14:587), Hoang et al. 2018 (UFBoot2, Mol. Biol. Evol. 35:518); diversity: Anderson 2001 (PERMANOVA, Austral Ecol. 26:32), Anderson 2006 (Biometrics 62:245), Chao 1987 (Biometrics 43:783), Hurlbert 1971 (Ecology 52:577)."));
add(bullet("Only cite methods you actually used; each module page names its references."));
add(H2("8.4 Supporting Information"));
add(bullet("The verification record (Step 2 output and the Step 3 comparison table)."));
add(bullet("Settings of each analysis (tolerances, models, windows, LOQ handling) — the exported report contains them."));
add(bullet("Raw data in a public repository where possible (e.g. MassIVE, MetaboLights or Zenodo for MS data)."));

// ---------------------------------------------------------------- 9
add(H1("9. Regulated work (GLP, GMP, ISO/IEC 17025)"));
add(P("For data that go to authorities or are produced under a quality system, the validation must follow the " +
  "applicable framework (OECD GLP Advisory Document No. 17 on computerised systems; GAMP 5; ISO/IEC 17025 §7.11; " +
  "EU GMP Annex 11). In addition to Steps 1–7 this means:"));
add(bullet("Written user requirements and a risk assessment of the functions you use."));
add(bullet("Approved IQ/OQ/PQ protocols with pre-defined acceptance criteria, executed and signed, and a validation report."));
add(bullet("Change control: every update re-assessed and re-verified before use."));
add(bullet("Access control, audit trail and electronic signatures. **JILFEMA has no user log-in, audit trail or e-signatures**, so it is not compliant with 21 CFR Part 11 / Annex 11 on its own; compensate with procedures (controlled computer, printed and signed reports) or use it for research only."));

// ---------------------------------------------------------------- 10
add(H1("10. Known limitations of this version"));
add(table(["Area", "Limitation", "What to do"], [
  ["Waters direct reading", "The 12-byte peak layout of the Xevo G3 is decoded from public format notes; it has not yet been confirmed on a real G3 data file", "Rely on it only when the TIC check in the File summary says verified; confirm once against msconvert (Section 6.5)"],
  ["Waters DDA, MRM, SIR functions", "Not decoded directly", "Converted automatically with msconvert (must be installed)"],
  ["Acquisition-mode labels", "Inferred from the data (marked \"likely\")", "Confirm with the instrument method"],
  ["EQS values", "2013/39/EU list; later revisions not built in", "Check and edit values; record the source"],
  ["Williams test, bootstraps", "Monte-Carlo: results vary slightly between runs (±0.01 in critical values)", "Report the number of simulations; results are reproducible with the fixed seed"],
  ["Charts in Word/PDF without Chrome", "Redrawn in a simplified style", "Use the camera icon or HTML report for exact charts"],
  ["Formula / compound probabilities", "Relative to the candidates considered; scoring weights are fixed defaults (not trained on your instrument)", "Check on known compounds (Section 6.5); report the evidence, not only the probability"],
  ["Transformation-product rules", "JILFEMA's own rule set (32 reactions); does not cover every enzyme or abiotic pathway (e.g. photolysis, ozonation)", "Compare with BioTransformer or enviPath for important parents; confirm TPs experimentally"],
  ["Structure features on the tablet", "RDKit is loaded only if the tablet's Pyodide provides it; not yet confirmed on a device", "Use the computer version for publication work"],
  ["Help chat assistant", "The offline assistant answers from the built-in help and simple rules; JILFEMA AI (local model) writes freer answers but can be wrong", "Check AI answers against the help source shown and the guidelines; never report numbers from the chat"],
  ["JILFEMA AI", "Tested here with the real engine and a tiny test model; answer quality with the real models not yet checked on your computer; not on tablets", "Ask it 5–10 questions whose answers you know before relying on it; prefer the larger model for method advice"],
  ["96-well plate test", "One plate format (8 × 12); outliers flagged by Grubbs per treatment (about one false flag per plate on average)", "Exclude wells only with a documented reason; cross-check one plate by hand (Section 6.3)"],
  ["Desktop installers", "Not code-signed; the desktop window was tested by automatic builds, not yet by hand on every system", "Check the SHA-256 checksum; use the browser version if the window does not open"],
  ["Tablet version", "Slower; fewer resamples; no vendor converters; not yet tested end-to-end on a device", "Use the computer version for publication analyses"],
  ["Phylogenetic trees", "Maximum likelihood needs IQ-TREE installed separately; the IQ-TREE connection was tested with a stand-in program, not yet with IQ-TREE itself on your computer", "Run one ML tree and compare with IQ-TREE run by hand (same model and support values) before relying on it"],
  ["Mixed models", "p-values of fixed effects use the normal approximation (no Satterthwaite/Kenward-Roger df)", "With few groups, interpret p near 0.05 with care or confirm in R (lmerTest)"],
  ["Activity log", "Records actions in JILFEMA; it is not tamper-proof", "Keep project files under your quality system's document control"],
  ["Built-in alignment", "Centre-star from pairwise alignments; suited to marker genes of similar length", "Install MAFFT, MUSCLE or Clustal Omega for many or diverse sequences"],
  ["Sequence identification", "Only against references you load; no online BLAST", "Download reference sets (SILVA, NCBI, UNITE) and record their version"],
  ["Non-target screening", "Validated on simulated studies; not yet compared with MZmine/XCMS on your data; no MS/MS annotation inside the feature table", "Cross-check one study (Section 6.13); identify features with the identification tools"],
  ["GUTS-RED", "Constant exposure only; no time-variable profiles", "Use openGUTS or R morse for variable exposure and regulatory use"],
  ["Spatial analysis", "IDW interpolation only (no kriging); local equirectangular projection (fine within a few hundred km); map backgrounds need internet and follow the providers' terms", "Use projected coordinates for large areas; kriging in R gstat if uncertainty maps are needed"],
  ["Instrument readers", "Tested with synthetic files laid out like the exports; vendors change formats", "Check the first file of each instrument (Section 6.16)"],
  ["Translations", "Menus, buttons and titles only; machine translations; Hausa, Yorùbá and Igbo are drafts; Abua is an empty template", "Native speakers can complete and correct them (❓ Help → 🌐 Translations)"],
  ["R-style charts", "JILFEMA's own implementation of the ideas of the R packages, drawn with Plotly; not identical in look to R graphics", "Statistics on the charts were checked (Section 4.1); adjust the look with themes and Edit chart"],
  ["Quantitation batch", "Peak boundaries by valley/baseline rules; Gaussian/EMG fits optional; tested on simulated files only", "Compare one batch with your vendor software (Section 6.17); integrate difficult peaks by hand"],
  ["Retention-time prediction", "QSRR from 2D descriptors trained on your own standards only; no transfer to other columns without new standards (except projection)", "Report RMSE and domain; confirm with standards"],
  ["Online look-ups", "Depend on the services being available and their current contents; GNPS spectrum search via its web page; MassBank API format may change", "Save the candidate tables; check the online log"],
  ["Feature annotation", "Scores are relative evidence, not probabilities; library and in-silico scores need MS/MS scans of the feature; RT evidence needs a list with retention times measured on your system", "Report the evidence and level, confirm important identifications with standards"],
  ["Vendor files", "Read through mzML (Waters full scan/MSᴱ also directly); instrument method, tune and audit-trail details of Xcalibur, MassLynx and MassHunter are not read", "Keep the vendor files and methods with the data; convert with msconvert or ThermoRawFileParser"],
  ["Regulatory compliance", "No audit trail or e-signatures", "Research use, or procedural controls (Section 9)"],
], [0.22, 0.43, 0.35]));

// ---------------------------------------------------------------- 11
add(H1("11. Step 7 — After every update"));
add(...numbered([
  "Read the CHANGELOG to see what changed and which modules are affected.",
  "Repeat Step 1 (new version records) and Step 2 (tests).",
  "If a module you use changed, repeat its Step 3 cross-check on the same subset as before; results should be unchanged or the change explained.",
  "Do not change version in the middle of a study unless needed; if you must, re-analyse the study with the new version.",
]));

// ---------------------------------------------------------------- appendices
add(new Paragraph({ children: [new PageBreak()] }));
add(H1("12. Help, chart editing and reports inside JILFEMA"));
add(P("JILFEMA has a built-in **❓ Help** page (last item in the sidebar). It does not replace this guide; it explains how to use each module."));
add(H2("12.1 The Help page"));
add(bullet("**What would you like to do?** The drop-down at the top of Help chooses between the chat assistant, browsing the help with demo charts, a quick search, and the questions & what-to-try list."));
add(bullet("**💬 Chat & suggestions**: an offline assistant. It runs on your computer from the built-in help and is not an AI service. Ask how to do something, what to try when a result looks wrong (EC50 fit fails, low R², wide intervals, outliers), which chart or statistical test suits your data, or \"what can I do with my data?\". For the test choice it checks normality and equal variances in your groups. Its suggestions are starting points: confirm the method against your guideline before reporting. Your questions are remembered in ~/.jilfema/assistant_memory.json on your computer only, to suggest related topics. Untick *Remember my questions* to stop this; *Forget my questions* deletes the file. When it has no answer it writes the question to copy and ask online. That text lists your column names and types but no values; check that the column names are not confidential before you share it."));
add(bullet("**🧠 JILFEMA AI** (optional, computers only): a local language model (llama.cpp with an open-licence model: Qwen2.5 or Phi-3) writes the chat answers from JILFEMA's help and a summary of your data. The model is downloaded once from Hugging Face and checked by size and SHA-256; afterwards nothing leaves the computer. **The AI is a writing aid, not a validated calculation**: it can state wrong facts or misremember menus. Never copy numbers or method choices from it into a report without checking them in the module and the guideline; the help passage it used is shown under each answer. Record in your notes if AI suggestions influenced an analysis choice."));
add(bullet("**Quick search**: type a question in your own words (e.g. \"How do I get EC50 for Daphnia?\"). JILFEMA searches its own help and a list of common questions on your computer and shows the best answers, with buttons to open the help section or go to the page. It is a search of the built-in help, not an AI service: it does not answer questions the help does not cover."));
add(bullet("**📘 Validation guide (full text)**: this guide is also inside JILFEMA (Help → Browse), and the chat assistant and JILFEMA AI answer from it as well as from the user manual. Help downloads both as Word files."));
add(bullet("**Browse the help**: how to use every module, step-by-step workflows (identify an unknown peak, transformation products, EC50 and PNEC, method validation, 96-well plate tests …) and frequently asked questions."));
add(bullet("**Demo charts**: each section shows example charts made from the built-in example data; **Load the example data** lets you make the same chart yourself, which is a quick way to learn a module before using your own data."));
add(bullet("**❓ How to use this page**: a short help panel at the top of every page. The whole help can be downloaded as Word."));
add(H2("12.2 Switching between pages"));
add(P("Loaded files, results and the settings of every page are kept while the browser tab is open, so you can work in MS identification, switch to Ecotoxicology and come back without starting over. Closing the tab clears the session: export what you need (tables, charts, report)."));
add(H2("12.3 Editing charts"));
add(bullet("**✏️ Edit chart** above every chart: title, axis titles, axis ranges, log axes, font size, height, grid lines and legend position. The edits are used in the image export (camera icon) and in the report."));
add(bullet("Editing changes only how the chart looks, never the numbers. Do not use axis ranges to hide data points; state any axis break or log scale in the figure caption."));
add(bullet("**Equation and R²** (calibration, standard addition, regression): shown on the chart, above it or in the legend. The values shown are rounded; report the parameters with their standard errors from the parameter table."));
add(H2("12.4 Checking the report before downloading"));
add(numbered(["Collect results with **➕ Add chart/table to report**.", "In **📄 Report** edit titles and comments, tables (✏️ Edit table) and charts (✏️ Edit chart).", "Click **Build report files** and check **👁️ Preview before downloading** (the PDF pages, or the whole document as a web page).", "Change anything above and build again, then download Word, PDF, Excel or HTML."]));
add(bullet("If you edit numbers in a report table, the report no longer matches the calculation: only correct typing errors in labels or comments, and keep the original export as raw evidence."));
add(H2("12.5 Excel outputs of the 96-well plate test"));
add(bullet("**Organised data**: plate layout, readings as plates (colour-scaled) and one row per well, for your own calculations."));
add(bullet("**Results**: concentration–response table, EC values, plate checks, with real Excel charts next to the data (editable in Excel), plus a sheet with every well."));

add(H1("13. Desktop app, browser version and security"));
add(H2("13.1 Two ways to run the same JILFEMA"));
add(bullet("**Desktop app**: installed from JILFEMA-Setup (Windows) or the .dmg (Mac); opens in its own window from a desktop icon, with Python and all packages inside, so nothing else needs installing. Its menu has **Open in web browser**."));
add(bullet("**Browser version** (the zip): start_windows.bat or start_mac.command; needs Python 3.10+ and installs the packages once."));
add(bullet("Both run the same code, so results are identical. For a publication, record which one and which version you used (Section 3)."));
add(bullet("The installers are not code-signed: Windows shows \"unknown publisher\" (More info → Run anyway); on a Mac right-click → Open the first time. Download installers only from your own GitHub repository and compare the SHA-256 checksum published with them."));
add(H2("13.2 Security measures"));
add(table(["Measure", "What it protects against"], [
  ["Server only on this computer (127.0.0.1), free port", "Other computers on the network cannot reach JILFEMA"],
  ["New random access key at every start (in the address)", "Other programs or users on the same computer cannot open your session; a page without the key shows Access denied"],
  ["Cross-site request protection (XSRF) on", "Web pages you visit cannot send commands to JILFEMA"],
  ["No usage statistics", "Nothing about your work leaves the computer"],
  ["Online only when you start it", "Package installation (PyPI over HTTPS), library downloads, the chart-image engine, the tablet's first start"],
  ["Downloads: HTTPS, approved sites only (also after redirects), size limit, library/data file types only", "Downloading from a wrong or fake site, or downloading programs"],
  ["AI models: only from huggingface.co, .gguf model files only, size and SHA-256 checked against the published list; the model runs on this computer and only writes text", "A damaged or swapped model file; your data or questions leaving the computer"],
  ["Download log with SHA-256 checksum (~/.jilfema/online_log.txt)", "Lets you check later what was downloaded, from where and when"],
  ["Cached files read without code execution (no pickle)", "Malicious cache files cannot run code"],
], [0.45, 0.55]));
add(H2("13.3 What you should do"));
add(bullet("Keep the computer's operating system and antivirus up to date; JILFEMA's own measures do not replace them."));
add(bullet("Do not share the address shown by the launcher (it contains the access key) while JILFEMA is running."));
add(bullet("For sensitive data, keep the raw files in an encrypted or access-controlled folder; JILFEMA does not copy them elsewhere, except its cache under ~/.jilfema (delete it to remove cached data)."));
add(bullet("Run tests/test_security.py after updates (Section 11)."));

add(H1("Appendix A — Verification record (template)"));
add(table(["Field", "Entry"], [
  ["Project / study", ""], ["Analyst", ""], ["Date", ""], ["JILFEMA version (commit)", ""],
  ["Zip SHA-256", ""], ["Python version / environment.txt kept", ""], ["Operating system", ""],
  ["Converters and versions (if used)", ""], ["Built-in tests: all passed? (attach output)", "☐ yes   ☐ no"],
], [0.40, 0.60]));
add(gap());
add(H2("Cross-check results"));
add(table(["Analysis / sample", "Quantity", "JILFEMA", "Reference software (name, version)", "Difference (%)", "Criterion", "Pass"],
  Array.from({ length: 8 }, () => ["", "", "", "", "", "", "☐"]), [0.17, 0.13, 0.12, 0.22, 0.12, 0.14, 0.10]));
add(gap());
add(P("Conclusion: ☐ fit for the intended use   ☐ not fit — reason: ______________________"));
add(P("Signature: ______________________     Date: ____________"));

add(H1("Appendix B — Running JILFEMA reproducibly"));
add(bullet("Start: double-click start_windows.bat; JILFEMA opens at http://localhost:8501 (your computer only)."));
add(bullet("The first start installs the packages listed in requirements.txt into the JILFEMA folder (.venv)."));
add(bullet("To reproduce an environment exactly on another computer: install the same Python version, then **pip install -r environment.txt** from your record."));
add(bullet("Large LC-MS files create an index under C:\\Users\\<you>\\.jilfema\\cache; it can be deleted at any time and is rebuilt automatically."));

// ---------------------------------------------------------------- document
const doc = new Document({
  creator: "JILFEMA", title: "JILFEMA validation guide", features: { updateFields: true },
  styles: {
    default: { document: { run: { font: "Calibri", size: 22 } } },
    paragraphStyles: [
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 32, bold: true, color: ACCENT }, paragraph: { spacing: { before: 360, after: 160 }, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 26, bold: true, color: "333333" }, paragraph: { spacing: { before: 240, after: 120 }, outlineLevel: 1 } },
      { id: "Heading3", name: "Heading 3", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 23, bold: true }, paragraph: { spacing: { before: 200, after: 100 }, outlineLevel: 2 } },
    ],
  },
  numbering: { config: numberingConfigs },
  sections: [{
    properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 1134, bottom: 1134, left: 1134, right: 1134 } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER,
      children: [new TextRun({ text: "JILFEMA validation guide — page ", size: 18, color: "777777" }),
        new TextRun({ children: [PageNumber.CURRENT], size: 18, color: "777777" })] })] }) },
    children: body,
  }],
});
Packer.toBuffer(doc).then((buf) => {
  fs.writeFileSync(process.argv[2], buf);
  console.log("written", process.argv[2], buf.length, "bytes");
});
