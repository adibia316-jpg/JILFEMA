"""A draft "Statistical analysis / Data analysis" paragraph and its references, written from what was used in this
session: the modules whose results are in the report (or, without a report, the pages used), the main settings that
JILFEMA keeps, the titles of the report items, and the software versions. It is a starting point to check and edit,
not a replacement for describing the experiment."""

import re

STORE = "_jilfema_kept_widgets"

REFS = {
    "nestedcv": "Varma S., Simon R. (2006). Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics, 7, 91. https://doi.org/10.1186/1471-2105-7-91",
    "conformal": "Vovk V., Gammerman A., Shafer G. (2005). Algorithmic Learning in a Random World. Springer. https://doi.org/10.1007/b106715",
    "parambootstrap": "Davison A.C., Hinkley D.V. (1997). Bootstrap Methods and Their Application. Cambridge University Press. https://doi.org/10.1017/CBO9780511802843",
    "dunnett": "Dunnett C.W. (1955). A multiple comparison procedure for comparing several treatments with a control. Journal of the American Statistical Association, 50, 1096–1121.",
    "brunnermunzel": "Brunner E., Munzel U. (2000). The nonparametric Behrens–Fisher problem: asymptotic theory and a small-sample approximation. Biometrical Journal, 42, 17–25.",
    "hamedrao": "Hamed K.H., Rao A.R. (1998). A modified Mann-Kendall trend test for autocorrelated data. Journal of Hydrology, 204, 182–196.",
    "gameshowell": "Games P.A., Howell J.F. (1976). Pairwise multiple comparison procedures with unequal n's and/or variances. Journal of Educational Statistics, 1, 113–125.",
    "dunn": "Dunn O.J. (1964). Multiple comparisons using rank sums. Technometrics, 6, 241–252.",
    "erm1": "European Commission, Joint Research Centre. ERM Application Note 1: Comparison of a measurement result with the certified value. Consult the applicable edition.",
    "numpy": "Harris C.R. et al. (2020) Array programming with NumPy. Nature 585:357–362.",
    "scipy": "Virtanen P. et al. (2020) SciPy 1.0: fundamental algorithms for scientific computing in Python. "
             "Nat. Methods 17:261–272.",
    "pandas": "McKinney W. (2010) Data structures for statistical computing in Python. Proc. 9th Python in Science "
              "Conf., 56–61.",
    "statsmodels": "Seabold S., Perktold J. (2010) statsmodels: econometric and statistical modeling with Python. "
                   "Proc. 9th Python in Science Conf., 92–96.",
    "sklearn": "Pedregosa F. et al. (2011) Scikit-learn: machine learning in Python. J. Mach. Learn. Res. "
               "12:2825–2830.",
    "drc": "Ritz C., Baty F., Streibig J.C., Gerhard D. (2015) Dose-response analysis using R. PLoS ONE "
           "10:e0146021.",
    "oecd54": "OECD (2006) Current approaches in the statistical analysis of ecotoxicity data: a guidance to "
              "application. Series on Testing and Assessment No. 54. OECD, Paris.",
    "ssdtools": "Thorley J., Schwarz C. (2018) ssdtools: an R package to fit species sensitivity distributions. "
                "J. Open Source Softw. 3:1082.",
    "aldenberg": "Aldenberg T., Jaworska J.S. (2000) Uncertainty of the hazardous concentration and fraction "
                 "affected for normal species sensitivity distributions. Ecotoxicol. Environ. Saf. 46:1–18.",
    "mk": "Hirsch R.M., Slack J.R., Smith R.A. (1982) Techniques of trend analysis for monthly water quality data. "
          "Water Resour. Res. 18:107–121.",
    "sen": "Sen P.K. (1968) Estimates of the regression coefficient based on Kendall's tau. J. Am. Stat. Assoc. "
           "63:1379–1389.",
    "helsel": "Helsel D.R. (2012) Statistics for Censored Environmental Data Using Minitab and R, 2nd ed. Wiley.",
    "ich": "ICH (2023) Q2(R2) Validation of analytical procedures. International Council for Harmonisation.",
    "westgard": "Westgard J.O., Barry P.L., Hunt M.R., Groth T. (1981) A multi-rule Shewhart chart for quality "
                "control in clinical chemistry. Clin. Chem. 27:493–501.",
    "schymanski": "Schymanski E.L. et al. (2014) Identifying small molecules via high resolution mass spectrometry: "
                  "communicating confidence. Environ. Sci. Technol. 48:2097–2098.",
    "pyteomics": "Levitsky L.I. et al. (2019) Pyteomics 4.0: five years of development of a Python proteomics "
                 "framework. J. Proteome Res. 18:709–714.",
    "entropy": "Li Y. et al. (2021) Spectral entropy outperforms MS/MS dot product similarity for small-molecule "
               "compound identification. Nat. Methods 18:1524–1531.",
    "biopython": "Cock P.J.A. et al. (2009) Biopython: freely available Python tools for computational molecular "
                 "biology and bioinformatics. Bioinformatics 25:1422–1423.",
    "nj": "Saitou N., Nei M. (1987) The neighbor-joining method: a new method for reconstructing phylogenetic trees. "
          "Mol. Biol. Evol. 4:406–425.",
    "kimura": "Kimura M. (1980) A simple method for estimating evolutionary rates of base substitutions through "
              "comparative studies of nucleotide sequences. J. Mol. Evol. 16:111–120.",
    "felsenstein": "Felsenstein J. (1985) Confidence limits on phylogenies: an approach using the bootstrap. "
                   "Evolution 39:783–791.",
    "anderson": "Anderson M.J. (2001) A new method for non-parametric multivariate analysis of variance. Austral "
                "Ecol. 26:32–46.",
    "mice": "van Buuren S., Groothuis-Oudshoorn K. (2011) mice: multivariate imputation by chained equations in R. "
            "J. Stat. Softw. 45(3):1–67.",
    "rubin": "Rubin D.B. (1987) Multiple Imputation for Nonresponse in Surveys. Wiley, New York.",
    "little": "Little R.J.A. (1988) A test of missing completely at random for multivariate data with missing "
              "values. J. Am. Stat. Assoc. 83:1198–1202.",
    "tukey": "Tukey J.W. (1949) Comparing individual means in the analysis of variance. Biometrics 5:99–114.",
    "iqtree": "Minh B.Q. et al. (2020) IQ-TREE 2: new models and efficient methods for phylogenetic inference in "
              "the genomic era. Mol. Biol. Evol. 37:1530–1534.",
    "mixed": "Pinheiro J.C., Bates D.M. (2000) Mixed-Effects Models in S and S-PLUS. Springer, New York.",
    "glm": "McCullagh P., Nelder J.A. (1989) Generalized Linear Models, 2nd ed. Chapman & Hall, London.",
    "cohen": "Cohen J. (1988) Statistical Power Analysis for the Behavioral Sciences, 2nd ed. Lawrence Erlbaum.",
    # measurement uncertainty, proficiency testing, precision
    "gum": "JCGM 100:2008. Evaluation of measurement data — Guide to the expression of uncertainty in measurement "
           "(GUM). Joint Committee for Guides in Metrology.",
    "gum_mc": "JCGM 101:2008. Evaluation of measurement data — Supplement 1 to the GUM: propagation of "
              "distributions using a Monte Carlo method. Joint Committee for Guides in Metrology.",
    "eurachem": "Ellison S.L.R., Williams A. (eds.) (2012) Eurachem/CITAC Guide CG4: Quantifying Uncertainty in "
                "Analytical Measurement, 3rd ed.",
    "nordtest": "Magnusson B., Näykki T., Hovind H., Krysell M., Sahlin E. (2017) Handbook for Calculation of "
                "Measurement Uncertainty in Environmental Laboratories. Nordtest Report TR 537, ed. 4.",
    "iso13528": "ISO 13528:2022. Statistical methods for use in proficiency testing by interlaboratory comparison. "
                "International Organization for Standardization, Geneva.",
    "iso5725": "ISO 5725-2:2019. Accuracy (trueness and precision) of measurement methods and results — Part 2: "
               "Basic method for the determination of repeatability and reproducibility of a standard measurement "
               "method. International Organization for Standardization, Geneva.",
    "passing": "Passing H., Bablok W. (1983) A new biometrical procedure for testing the equality of measurements from "
               "two different analytical methods. J. Clin. Chem. Clin. Biochem. 21:709–720.",
    "deming": "Linnet K. (1990) Estimation of the linear relationship between the measurements of two methods with "
              "proportional errors. Stat. Med. 9:1463–1473.",
    "blandaltman": "Bland J.M., Altman D.G. (1986) Statistical methods for assessing agreement between two methods "
                   "of clinical measurement. Lancet 327:307–310.",
    "tost": "Schuirmann D.J. (1987) A comparison of the two one-sided tests procedure and the power approach for "
            "assessing the equivalence of average bioavailability. J. Pharmacokinet. Biopharm. 15:657–680.",
    "notame": "Klåvus A., Kokla M., Noerman S. et al. (2020) “notame”: workflow for non-targeted LC–MS metabolic "
              "profiling. Metabolites 10:135; Broadhurst D. et al. (2018) Metabolomics 14:72 (D-ratio, QC criteria).",
    "pqn": "Dieterle F., Ross A., Schlotterbeck G., Senn H. (2006) Probabilistic quotient normalization as robust "
           "method to account for dilution of complex biological mixtures. Anal. Chem. 78:4281–4290.",
    "massql": "Jarmusch A.K., Aron A.T., Petras D. et al. (2025) A universal language for finding mass spectrometry "
              "data patterns (MassQL). Nat. Methods.",
    "metabcombiner": "Habra H., Kachman M., Bullock K. et al. (2021) metabCombiner: paired untargeted LC-HRMS "
                     "metabolomics feature matching and concatenation of disparately acquired data sets. Anal. Chem. "
                     "93:5028–5036.",
    "butina": "Butina D. (1999) Unsupervised data base clustering based on Daylight's fingerprint and Tanimoto "
              "similarity. J. Chem. Inf. Comput. Sci. 39:747–750; Cao Y. et al. (2008) ChemmineR, Bioinformatics "
              "24:1733–1734.",
    "vandendool": "van den Dool H., Kratz P.D. (1963) A generalization of the retention index system including "
                  "linear temperature programmed gas-liquid partition chromatography. J. Chromatogr. 11:463–471.",
    "poma": "Castellano-Escuder P., González-Domínguez R., Carmona-Pontaque F. et al. (2021) POMAShiny: a "
            "user-friendly web-based workflow for metabolomics and proteomics data analysis. PLoS Comput. Biol. "
            "17:e1009148.",
    "cwt": "Du P., Kibbe W.A., Lin S.M. (2006) Improved peak detection in mass spectrum by incorporating continuous "
           "wavelet transform-based pattern matching. Bioinformatics 22:2059–2065 (MassSpecWavelet).",
    "qrilc": "Lazar C., Gatto L., Ferro M., Bruley C., Burger T. (2016) Accounting for the multiple natures of missing "
             "values in label-free quantitative proteomics data sets. J. Proteome Res. 15:1116–1125 (imputeLCMD).",
    "missforest": "Stekhoven D.J., Bühlmann P. (2012) MissForest — non-parametric missing value imputation for "
                  "mixed-type data. Bioinformatics 28:112–118.",
    "mai": "Dekermanjian J.P., Shaddox E., Nandy D. et al. (2022) Mechanism-aware imputation: a two-step approach in "
           "handling missing values in metabolomics. BMC Bioinformatics 23:179.",
    "qcrlsc": "Dunn W.B., Broadhurst D., Begley P. et al. (2011) Procedures for large-scale metabolic profiling of "
              "serum and plasma using gas chromatography and liquid chromatography coupled to mass spectrometry. "
              "Nat. Protoc. 6:1060–1083 (QC-based LOESS signal correction; also statTarget, Luan et al. 2018).",
    "limma": "Smyth G.K. (2004) Linear models and empirical Bayes methods for assessing differential expression in "
             "microarray experiments. Stat. Appl. Genet. Mol. Biol. 3:Article 3.",
    "opls": "Trygg J., Wold S. (2002) Orthogonal projections to latent structures (O-PLS). J. Chemometrics "
            "16:119–128; Thévenot E.A. et al. (2015) J. Proteome Res. 14:3322–3335 (ropls).",
    "mspurity": "Lawson T.N., Weber R.J.M., Jones M.R. et al. (2017) msPurity: automated evaluation of precursor ion "
                "purity for mass spectrometry-based fragmentation in metabolomics. Anal. Chem. 89:2432–2439.",
    "autotuner": "McLean C., Kujawinski E.B. (2020) AutoTuner: high fidelity and robust parameter selection for "
                 "metabolomics data processing. Anal. Chem. 92:5724–5732.",
    "iimn": "Schmid R., Petras D., Nothias L.-F. et al. (2021) Ion identity molecular networking for mass "
            "spectrometry-based metabolomics in the GNPS environment. Nat. Commun. 12:3832.",
    "fbmn": "Nothias L.-F., Petras D., Schmid R. et al. (2020) Feature-based molecular networking in the GNPS "
            "analysis environment. Nat. Methods 17:905–908.",
    "gnps_net": "Wang M., Carver J.J., Phelan V.V. et al. (2016) Sharing and community curation of mass spectrometry "
                "data with Global Natural Products Social Molecular Networking. Nat. Biotechnol. 34:828–837.",
    "usp621": "United States Pharmacopeia, General Chapter <621> Chromatography (harmonised with Ph. Eur. 2.2.46): "
              "system suitability (tailing factor, plate number, resolution).",
    "qsrr": "Kaliszan R. (2007) QSRR: quantitative structure-(chromatographic) retention relationships. Chem. Rev. "
            "107:3212–3246.",
    "predret": "Stanstrup J., Neumann S., Vrhovšek U. (2015) PredRet: prediction of retention time by direct mapping "
               "between multiple chromatographic systems. Anal. Chem. 87:9421–9428.",
    "projection": "Malm L., Kruve A. (2025) Do experimental projection methods outperform retention time prediction "
                  "models in non-target screening? Analyst (RSC).",
    "recal": "Zubarev R., Mann M. (2007) On the proper use of mass accuracy in proteomics. Mol. Cell. Proteomics "
             "6:377–381.",
    "sante": "European Commission (2021) SANTE/11312/2021: Analytical quality control and method validation "
             "procedures for pesticide residues analysis in food and feed.",
    # survival
    "km": "Kaplan E.L., Meier P. (1958) Nonparametric estimation from incomplete observations. J. Am. Stat. Assoc. "
          "53:457–481.",
    "logrank": "Mantel N. (1966) Evaluation of survival data and two new rank order statistics arising in its "
               "consideration. Cancer Chemother. Rep. 50:163–170.",
    "guts": "Jager T., Albert C., Preuss T.G., Ashauer R. (2011) General unified threshold model of survival — a "
            "toxicokinetic-toxicodynamic framework for ecotoxicology. Environ. Sci. Technol. 45:2529–2540.",
    "efsa_tktd": "EFSA PPR Panel (2018) Scientific Opinion on the state of the art of toxicokinetic/toxicodynamic "
                 "(TKTD) effect models for regulatory risk assessment of pesticides for aquatic organisms. EFSA J. "
                 "16(8):5377.",
    # non-target screening
    "xcms": "Smith C.A., Want E.J., O'Maille G., Abagyan R., Siuzdak G. (2006) XCMS: processing mass spectrometry "
            "data for metabolite profiling using nonlinear peak alignment, matching, and identification. Anal. Chem. "
            "78:779–787.",
    "centwave": "Tautenhahn R., Böttcher C., Neumann S. (2008) Highly sensitive feature detection for high "
                "resolution LC/MS. BMC Bioinformatics 9:504.",
    "bh": "Benjamini Y., Hochberg Y. (1995) Controlling the false discovery rate: a practical and powerful approach "
          "to multiple testing. J. R. Stat. Soc. B 57:289–300.",
    # spatial statistics
    "moran": "Moran P.A.P. (1950) Notes on continuous stochastic phenomena. Biometrika 37:17–23.",
    "cliff_ord": "Cliff A.D., Ord J.K. (1981) Spatial Processes: Models and Applications. Pion, London.",
    "anselin": "Anselin L. (1995) Local indicators of spatial association — LISA. Geogr. Anal. 27:93–115.",
    "getis_ord": "Getis A., Ord J.K. (1992) The analysis of spatial association by use of distance statistics. "
                 "Geogr. Anal. 24:189–206.",
    "ord_getis": "Ord J.K., Getis A. (1995) Local spatial autocorrelation statistics: distributional issues and an "
                 "application. Geogr. Anal. 27:286–306.",
    "shepard": "Shepard D. (1968) A two-dimensional interpolation function for irregularly-spaced data. Proc. 23rd "
               "ACM National Conference, 517–524.",
    # statistics on charts
    "welch_anova": "Welch B.L. (1951) On the comparison of several mean values: an alternative approach. Biometrika "
                   "38:330–336.",
    "games_howell": "Games P.A., Howell J.F. (1976) Pairwise multiple comparison procedures with unequal n's and/or "
                    "variances: a Monte Carlo study. J. Educ. Stat. 1:113–125.",
    "kruskal": "Kruskal W.H., Wallis W.A. (1952) Use of ranks in one-criterion variance analysis. J. Am. Stat. "
               "Assoc. 47:583–621.",
    "dunn": "Dunn O.J. (1964) Multiple comparisons using rank sums. Technometrics 6:241–252.",
    "holm": "Holm S. (1979) A simple sequentially rejective multiple test procedure. Scand. J. Stat. 6:65–70.",
    "hedges": "Hedges L.V. (1981) Distribution theory for Glass's estimator of effect size and related estimators. "
              "J. Educ. Stat. 6:107–128.",
    "ggstatsplot": "Patil I. (2021) Visualizations with statistical details: the 'ggstatsplot' approach. J. Open Source "
                   "Softw. 6:3167.",
}


NOEC_NAMES = {"Dunnett": "Dunnett's test", "Williams (step-down)": "the step-down Williams test",
              "Jonckheere-Terpstra (step-down)": "the step-down Jonckheere-Terpstra test",
              "Dunn (Holm)": "Dunn many-to-control rank tests with tie correction and Holm adjustment",
              "Welch (Holm)": "Welch many-to-control t-tests with Holm adjustment",
              "Mann-Whitney (Holm)": "Mann-Whitney tests with Holm correction"}


def _lower(names):
    return [n if n.startswith("Weibull") else n[:1].lower() + n[1:] for n in names]


def _kept(S, key, default=None):
    if key in S:
        return S[key]
    return S.get(STORE, {}).get(key, default)


def _join(words):
    words = [w for w in words if w]
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1] if words else ""


def modules_used(S):
    """Pages whose results are in the report; without a report, the pages opened in this session."""
    items = S.get("report_items", [])
    mods = [str(i.get("module", "")) for i in items if i.get("module")]
    if not mods:
        mods = [e["Detail"] for e in S.get("activity_log", []) if e.get("Action") == "Opened page"]
    seen = []
    for m in mods:
        if m and m not in seen and m not in ("Report", "Help", "Data"):
            seen.append(m)
    return seen


def _titles(S):
    return " ".join(f"{i.get('title', '')} {i.get('note', '')}" for i in S.get("report_items", [])).lower()


def write(S):
    """(paragraph text, [references]) for the session-state mapping S."""
    from jilfema import activity
    v = activity.versions()
    used = modules_used(S)
    titles = _titles(S)
    refs = ["numpy", "scipy", "pandas"]
    parts = []
    libs = ["NumPy", "SciPy", "pandas"]
    if any(m in used for m in ("Hypothesis tests", "Correlation & regression", "Calibration & validation",
                               "Design of experiments", "Ecotoxicology", "Kinetics & degradation",
                               "Water quality", "Multivariate (PCA, HCA, PLS)")):
        libs.append("statsmodels")
        refs.append("statsmodels")
    if "Multivariate (PCA, HCA, PLS)" in used:
        libs.append("scikit-learn")
        refs.append("sklearn")
    parts.append(f"Data were analysed with JILFEMA {v['JILFEMA']} (Python {v['Python']}; {_join(libs)}).")
    for m in used:
        txt, r = _module(m, S, titles)
        if txt:
            parts.append(txt)
            refs += r
    if S.get("mi_result"):
        params = S["mi_result"][0]
        parts.append(f"Missing values were handled by multiple imputation by chained equations with predictive mean "
                     f"matching (m = {params[1]} imputations, {params[2]} iterations; variables: "
                     f"{_join(list(map(str, params[0])))}); results were pooled with Rubin's rules, and Little's test "
                     f"was used to assess whether values were missing completely at random.")
        refs += ["mice", "rubin", "little"]
    elif "missing" in titles or "below limit" in titles or "ros" in titles.split():
        parts.append("Values below the limit of quantification were treated as censored data (regression on order "
                     "statistics or Kaplan-Meier estimates) rather than substituted.")
        refs.append("helsel")
    refs += [key for key in S.get("validation_method_keys", []) if key in REFS]
    parts.append("Statistical significance was assessed at α = 0.05 unless stated otherwise.")
    out = []
    for r in refs:
        if r not in out:
            out.append(r)
    return " ".join(parts), [REFS[r] for r in out]


def _module(m, S, titles):
    has = lambda *w: any(x in titles for x in w)  # noqa: E731
    if m == "Descriptive statistics":
        return ("Data were summarised as mean, standard deviation, relative standard deviation and 95 % confidence "
                "intervals; normality was checked with the Shapiro-Wilk test and normal Q-Q plots.", [])
    if m == "Hypothesis tests":
        selected = str(_kept(S,"ht_test","") or "")
        if selected.startswith("One-way"):
            mode=str(_kept(S,"ht_variance","") or "")
            if mode.startswith("Welch"):
                return ("Groups were compared using Welch's unequal-variance ANOVA and Games–Howell pairwise comparisons. Family-adjusted pairwise p-values and confidence intervals were reported.", ["gameshowell"])
            if mode.startswith("Equal") and str(_kept(S,"ht_control_posthoc","")).startswith("Treatments"):
                return ("Groups were compared using equal-variance ANOVA; treatment/control comparisons used Dunnett's procedure. This analysis assumes independent normal observations with equal variances.",["dunnett"])
            if mode.startswith("Equal"):
                return ("Groups were compared using equal-variance one-way ANOVA (Type II sums of squares) and Tukey HSD. Eta squared and omega squared were descriptive effect estimates.", ["tukey"])
        if selected.startswith("Non-parametric") and str(_kept(S,"ht_np","")).startswith("Brunner"):
            return ("Independent samples were compared using the two-sided Brunner–Munzel test with its t approximation for a relative stochastic effect of 0.5, allowing unequal distributions. This is not a test of equal means/medians.",["brunnermunzel"])
        tests = []
        for words, name in [(("welch",), "Welch's t-test"), (("paired",), "paired t-tests"),
                            (("anova",), "analysis of variance (ANOVA)"), (("tukey",), "Tukey's HSD post-hoc test"),
                            (("mann", "whitney"), "the Mann-Whitney U test"), (("kruskal",), "the Kruskal-Wallis test"),
                            (("wilcoxon",), "the Wilcoxon signed-rank test"), (("grubbs",), "Grubbs' outlier test"),
                            (("dixon",), "Dixon's Q test"), (("levene",), "Levene's test for equal variances")]:
            if has(*words):
                tests.append(name)
        text = ("Groups were compared with " + _join(tests) + "." if tests else
                "Groups were compared with t-tests or ANOVA, or with non-parametric tests where the assumptions of "
                "normality or equal variances were not met.")
        return text, ["tukey"] if has("tukey") else []
    if m == "Correlation & regression":
        return ("Relationships between variables were assessed with Pearson or Spearman correlation and least-squares "
                "regression, with residual diagnostics.", [])
    if m == "Calibration & validation":
        return ("Calibration curves were fitted by least-squares regression (weighting chosen from the residual "
                "pattern); residuals and back-calculated errors were reviewed, with lack-of-fit/Mandel tests where estimable. Detection "
                "and quantification were residual-based screening estimates. Approximate inverse-prediction intervals are conditional on the chosen weights; experimental ICH Q2(R2) guideline validation is separate.",
                ["ich"]) if not has("uncertainty", "nordtest", "budget", "proficiency", "precision experiment",
                                    "repeatability", "reproducibility") else _quality(S, has)
    if m == "Design of experiments":
        return ("The experimental design and the response-surface models were built and analysed by analysis of "
                "variance, with lack-of-fit tests and residual diagnostics.", [])
    if m == "Multivariate (PCA, HCA, PLS)":
        return ("Multivariate patterns were explored by principal component analysis on scaled data and hierarchical "
                "cluster analysis; PLS regression was validated by cross-validation.", [])
    if m == "Kinetics & degradation":
        return ("Degradation kinetics were fitted by non-linear least squares (zero-, first- and second-order models) "
                "and DT50/DT90 values derived from the best model.", [])
    if m == "Water quality":
        a = _kept(S, "wq_tr_alpha", 0.05)
        correction = _kept(S, "wq_tr_correction", "Original")
        return (f"Trends in concentrations were tested with Mann-Kendall ({correction} inference). "
                f"Seasonal Kendall assumes independent seasonal scores. Magnitudes were estimated with Sen's slope "
                f"(α = {a}); its intervals were not autocorrelation-corrected. Values below the limit of "
                "quantification were handled as described in the text.", ["mk", "sen"] + (["hamedrao"] if correction == "Hamed–Rao" else []))
    if m == "Ecotoxicology":
        bits, refs = [], []
        if has("dose", "ec50", "ec10", "ecx", "response") or not titles:
            models = _kept(S, "dr_models")
            ci = _kept(S, "dr_ciscale", "log scale")
            boot = _kept(S, "dr_boot", False)
            ecx = _kept(S, "dr_ecx", "10, 20, 50")
            bits.append("Concentration-response data were fitted with " +
                        (f"{_join(_lower(list(models)))} models" if models else "log-logistic and related models") +
                        f", selected by Akaike's information criterion; EC{ecx.replace(', ', '/EC')} values are given "
                        f"with 95 % confidence intervals (" + ("bootstrap" if boot else f"delta method, {ci}") + ").")
            refs.append("drc")
        if has("noec", "loec", "dunnett", "williams", "jonckheere"):
            test = _kept(S, "nc_method", "Dunnett")
            bits.append(f"NOEC and LOEC were determined with {NOEC_NAMES.get(test, test)} "
                        f"(α = {_kept(S, 'nc_alpha', 0.05)}), following OECD (2006).")
            refs.append("oecd54")
        if has("ssd", "hc5", "species sensitivity"):
            p = _kept(S, "ssd_p", 5.0)
            bits.append(f"Species sensitivity distributions were fitted by maximum likelihood "
                        f"({_join(_lower(list(_kept(S, 'ssd_models', []) or ['several distributions'])))}) and the "
                        f"HC{p:g} "
                        f"estimated by model averaging (AICc weights); the PNEC was the HC{p:g} divided by an "
                        f"assessment factor of {_kept(S, 'ssd_af', 3.0)}.")
            refs += ["ssdtools", "aldenberg"]
        if has("survival", "kaplan", "guts", "lt50", "lc50 over time") or S.get("sv_fits"):
            bits.append("Survival over time was described by Kaplan-Meier estimates (median lethal time, LT50) and "
                        "compared between concentrations with the log-rank test; LC50 values were estimated at each "
                        "observation time.")
            refs += ["km", "logrank"]
            if S.get("sv_fits") or has("guts"):
                models = list(S["sv_fits"][4]) if S.get("sv_fits") and isinstance(S["sv_fits"][4], dict) else []
                which = _join([f"GUTS-RED-{x}" for x in models]) or "the reduced GUTS models (SD and IT)"
                bits.append(f"Toxicokinetic-toxicodynamic modelling used {which}, fitted by maximum likelihood to the "
                            "numbers surviving at all times and concentrations, with LCx predicted for other "
                            "exposure durations (EFSA 2018).")
                refs += ["guts", "efsa_tktd"]
        return " ".join(bits), refs
    if m == "MS identification":
        text = ("LC-HRMS data were processed with JILFEMA (file reading with pyteomics); extracted-ion chromatograms "
                "used a mass window in ppm, spectra were compared with the spectral entropy similarity, and "
                "identification confidence was reported according to Schymanski et al. (2014).")
        refs = ["pyteomics", "entropy", "schymanski"]
        if S.get("nt_result") or has("feature table", "changed features", "suspect matches", "volcano"):
            ppm = _kept(S, "nt_ppm", 5)
            fc = _kept(S, "nt_fc", 3)
            text += (f" For non-target screening, features were detected in each run with a centWave-type algorithm "
                     f"({ppm} ppm), retention times were corrected by LOWESS on landmark features, features were "
                     f"aligned across runs and missing peaks re-integrated from the raw data; features were kept when "
                     f"at least {fc}-fold above the procedural blanks and with acceptable repeatability in the pooled "
                     f"QC samples. Group differences were tested with Welch's t-test on log-transformed areas and "
                     f"p-values adjusted by the Benjamini-Hochberg procedure.")
            refs += ["xcms", "centwave", "bh"]
        if S.get("nt_ann") is not None and len(S["nt_ann"]):
            text += (" Features were annotated against compound databases and spectral libraries, scoring the mass "
                     "error, isotope ratio, retention time, MS/MS spectral similarity and in-silico fragmentation; "
                     "confidence levels follow Schymanski et al. (2014).")
        if S.get("qb_last") or has("quantitation"):
            mdl, wt = _kept(S, "qb_model", "Linear"), _kept(S, "qb_weight", "1/x")
            org = _kept(S, "qb_origin", "Include intercept")
            pm = str(_kept(S, "qb_pmodel", "Sum"))
            text += (" Target compounds were quantified from extracted-ion or MRM chromatograms "
                     + ("(peak areas from fitted Gaussian shapes; " if pm.startswith("Gaussian") else
                        "(peak areas from fitted exponentially modified Gaussian shapes; " if pm.startswith("Tailing")
                        else "(") +
                     f"{_kept(S, 'qb_resp', 'Area').lower()}s"
                     + (", ratioed to the internal standards" if _uses_is(S) else "") +
                     f") with {mdl.lower()} calibration ({'no' if wt == 'None' else wt} weighting"
                     + (", forced through zero" if org.startswith("Force") else "") +
                     f"); results were flagged below the LOD/LOQ, above the calibration range, for retention-time "
                     f"shifts above {_kept(S, 'qb_rttol', 0.1):g} min and for qualifier ion ratios outside "
                     f"±{_kept(S, 'qb_irtol', 30.0):g} % (SANTE/11312/2021).")
            refs.append("sante")
            if S.get("qb_view") in ("🎯 Mass accuracy", "📐 Peak quality") or has("mass accuracy", "peak quality"):
                text += (" Mass accuracy was evaluated per peak as the intensity-weighted mean m/z across the "
                         "chromatographic peak; peak shape was characterised by the width at half height, the USP "
                         "tailing factor, the plate number and the resolution (USP <621>).")
                refs += ["recal", "usp621"]
        res_nt = S.get("nt_result") or {}
        if S.get("nt_notame"):
            text += (" Features were kept when their robust RSD in the pooled QCs was ≤ 20 %, their robust D-ratio "
                     "≤ 40 % and they were detected in ≥ 70 % of the QCs (notame).")
            refs.append("notame")
        if str(_kept(S, "nt_norm", "")).startswith("PQN"):
            text += " Samples were normalised by probabilistic quotient normalisation."
            refs.append("pqn")
        if S.get("nt_fs"):
            text += (f" Discriminating features were selected by {S['nt_fs'][1].lower()} with "
                     f"{S['nt_fs'][0]['folds']}-fold cross-validation (accuracy {100 * S['nt_fs'][0]['accuracy']:.0f} %).")
            refs.append("poma")
        if S.get("nt_cmb"):
            text += " Feature tables from two data sets were combined by m/z and mapped retention time (metabCombiner)."
            refs.append("metabcombiner")
        if str(_kept(S, "nt_pmeth", "")).startswith("Wavelet") and res_nt:
            text += " Chromatographic peaks were picked by the continuous wavelet transform (ridge lines)."
            refs.append("cwt")
        imp_ = str(_kept(S, "nt_impute", "Half"))
        if res_nt and not imp_.startswith("Half"):
            text += {"k": " Remaining missing values were imputed by k-nearest neighbours.",
                     "R": " Remaining missing values were imputed by random forest (missForest).",
                     "Q": " Remaining missing values were imputed as left-censored by QRILC.",
                     "M": " Remaining missing values were classified as below the detection limit (low-intensity "
                          "features, half of the feature minimum) or missing at random (random forest)."}.get(
                imp_[0], "")
            refs += {"k": [], "R": ["missforest"], "Q": ["qrilc"], "M": ["mai", "missforest"]}.get(imp_[0], [])
        if "table_before_drift" in res_nt:
            text += (" Signal drift and batch effects were corrected per feature with LOWESS curves fitted to the "
                     "pooled QC injections against injection order (QC-RLSC).")
            refs.append("qcrlsc")
        if str(_kept(S, "nt_test", "")).startswith("Moderated"):
            text = text.replace("Welch's t-test on log-transformed areas",
                                "moderated t-tests (empirical Bayes, limma) on log-transformed areas")
            refs.append("limma")
        if S.get("nt_pls"):
            m_ = S["nt_pls"]
            text += (f" Groups were compared by {m_['method']} (unit-variance scaled log areas; R²Y {m_['R2Y']:.2f}, "
                     f"Q² {m_['Q2']:.2f}, permutation p = {m_['p Q2']:.3f}) and features ranked by VIP.")
            refs.append("opls")
        if S.get("nt_auto_info") and not isinstance(S["nt_auto_info"], str):
            text += " Processing settings were estimated from the mass deviation and peak widths in a QC injection."
            refs.append("autotuner")
        if S.get("nt_iin"):
            text += (" Ion species of the same compound (adducts, in-source fragments, dimers, isotopes) were grouped "
                     "by peak-shape and area correlation and m/z rules (ion identity, after Schmid et al. 2021).")
            refs.append("iimn")
        if S.get("nt_net") and len(S["nt_net"][0]):
            text += (f" A feature-based molecular network was built from the MS/MS spectra (modified cosine ≥ "
                     f"{_kept(S, 'nt_mn_cos', 0.7):g}, ≥ {_kept(S, 'nt_mn_peaks', 4)} matched fragments, top "
                     f"{_kept(S, 'nt_mn_topk', 10)} edges per node, clusters ≤ {_kept(S, 'nt_mn_max', 100)} nodes).")
            refs += ["fbmn", "gnps_net"]
        if S.get("rt_model"):
            m_ = S["rt_model"]
            text += (f" Retention times of candidate structures were predicted with a QSRR model "
                     f"({m_['model'].lower()}, RDKit descriptors) trained on {m_['n']} reference standards "
                     f"(cross-validated RMSE {m_['rmse_cv']:.2f} min) and used as supporting evidence.")
            refs.append("qsrr")
        if S.get("nt_result") and "mz (measured)" in S["nt_result"].get("table", {}):
            text += " Feature m/z values were recalibrated with known compounds before annotation."
            refs.append("recal")
        return text, refs
    if m == "QC control charts":
        return ("Quality-control results were evaluated on Shewhart/Levey-Jennings charts with Westgard rules.",
                ["westgard"])
    if m == "Sequences & phylogeny":
        bits, refs = [], ["biopython"]
        if has("tree", "phylog", "newick") or _kept(S, "seq_tr_method"):
            meth = _kept(S, "seq_tr_method", "Neighbour-joining")
            model = _kept(S, "seq_tr_model", "Kimura 2-parameter (K2P)")
            reps = _kept(S, "seq_tr_reps", 100)
            bits.append(f"Sequences were aligned and a {meth.lower()} tree was built from {model} distances"
                        + (f", with {reps} bootstrap replicates" if reps else "") + ".")
            refs += ["nj", "kimura"] + (["felsenstein"] if reps else [])
        if S.get("seq_iq_result"):
            info = S["seq_iq_result"][2]
            ufb = _kept(S, "seq_iq_ufb", 1000)
            bits.append(f"A maximum-likelihood tree was inferred with IQ-TREE under the "
                        f"{info.get('Best-fit model (BIC)', info.get('Model', 'selected'))} model (chosen by BIC with "
                        f"ModelFinder)" + (f", with {ufb} ultrafast bootstrap replicates" if ufb else "") + ".")
            refs.append("iqtree")
        if has("diversity", "pcoa", "permanova", "shannon", "alpha") or _kept(S, "div_metric"):
            bits.append(f"Community diversity was described by alpha-diversity indices and compared between groups "
                        f"by PERMANOVA on {_kept(S, 'div_metric', 'Bray-Curtis')} distances "
                        f"({_kept(S, 'div_perms', 999)} permutations), visualised by PCoA.")
            refs.append("anderson")
        return " ".join(bits) or "Sequences were processed with Biopython.", refs
    if m == "Mixed models & GLMs":
        return ("Repeated or grouped measurements were analysed with linear mixed-effects models and counts or "
                "proportions with generalised linear models.", ["mixed", "glm"])
    if m == "Spatial analysis":
        kind = _kept(S, "sp_wkind", "Distance band")
        wtxt = (f"the {_kept(S, 'sp_k', 6)} nearest neighbours" if kind == "k nearest" else
                "inverse-distance weights" if kind == "Inverse distance" else "a fixed distance band")
        bits = [f"Spatial patterns were analysed with spatial weights defined by {wtxt}. Global spatial "
                f"autocorrelation was tested with Moran's I ({_kept(S, 'sp_perm', 999)} permutations), local "
                f"clusters and spatial outliers were identified with local Moran's I (LISA), and hot and cold spots "
                f"with the Getis-Ord Gi* statistic"
                + (" with a false-discovery-rate correction" if _kept(S, "sp_fdr", True) else "") + "."]
        refs = ["moran", "cliff_ord", "anselin", "getis_ord", "ord_getis"] + (["bh"] if _kept(S, "sp_fdr", True)
                                                                             else [])
        if has("idw", "interpolat"):
            bits.append(f"Concentrations between sites were interpolated by inverse distance weighting (power "
                        f"{_kept(S, 'sp_pow', 2.0):g}, chosen by leave-one-out cross-validation).")
            refs.append("shepard")
        return " ".join(bits), refs
    if m == "Chart builder":
        bits, refs = [], []
        if has("f_welch", "t_welch", "kruskal-wallis", "mann-whitney") or _kept(S, "ch_kind") == \
                "Groups with statistics (ggbetweenstats)":
            if _kept(S, "gs_type", "parametric") == "parametric":
                bits.append("Groups were compared with Welch's heteroscedastic ANOVA (or Welch's t-test for two "
                            "groups; effect sizes ω² or Hedges' g) followed by Games-Howell pairwise comparisons, "
                            "presented in the style of ggstatsplot.")
                refs += ["welch_anova", "games_howell", "hedges", "ggstatsplot"]
            else:
                bits.append("Groups were compared with the Kruskal-Wallis test (or Mann-Whitney test for two groups) "
                            "followed by Dunn's pairwise comparisons with Holm correction, presented in the style of "
                            "ggstatsplot.")
                refs += ["kruskal", "dunn", "holm", "ggstatsplot"]
        if _kept(S, "gv_pv", "None") not in ("None", None):
            test = "Welch's t-tests" if str(_kept(S, "gv_pm", "t")).startswith("t") else "Mann-Whitney tests"
            adj = _kept(S, "gv_pa", "holm")
            bits.append(f"Pairwise differences shown on the charts were tested with {test}"
                        + (f" with {'Holm' if adj == 'holm' else 'Benjamini-Hochberg' if adj == 'BH' else 'Bonferroni'}"
                           f" adjustment" if adj != "none" else "") + ".")
            refs += {"holm": ["holm"], "BH": ["bh"]}.get(adj, [])
        return " ".join(bits), refs
    if m == "Power & sample size":
        return ("Sample sizes were planned by power analysis (α = 0.05, power 0.80).", ["cohen"])
    return "", []


def _uses_is(S):
    last = S.get("qb_last")
    try:
        return bool(last and (last[1]["IS used"].astype(str) != "").any())
    except (KeyError, TypeError, IndexError):
        return False


def _quality(S, has):
    """Calibration page with measurement uncertainty and/or proficiency-test results in the report."""
    bits = ["Method-validation calculations were reviewed against the applicable experimental design; running these tools alone does not establish ICH Q2(R2) compliance."]
    refs = ["ich"]
    if has("uncertainty", "nordtest", "budget"):
        if has("nordtest") or str(_kept(S, "mu_how", "")).lower().startswith("top"):
            bits.append(f"Measurement uncertainty was estimated top-down following Nordtest TR 537, combining the "
                        f"within-laboratory reproducibility and the uncertainty of the bias, with a coverage factor "
                        f"k = {_kept(S, 'mu_k', 2.0):g}.")
            refs.append("nordtest")
        if has("budget") or not has("nordtest"):
            bits.append("A bottom-up uncertainty budget was calculated according to the GUM and the Eurachem/CITAC "
                        "guide, with sensitivity coefficients, Welch-Satterthwaite effective degrees of freedom"
                        + (" and a Monte Carlo check (JCGM 101)" if _kept(S, "mu_mc") else "") + ".")
            refs += ["gum", "eurachem"] + (["gum_mc"] if _kept(S, "mu_mc") else [])
    if has("proficiency"):
        src = str(_kept(S, "pt_src", "Robust"))
        bits.append("Proficiency-test results were evaluated according to ISO 13528 with "
                    + ("the robust mean of the participants (Algorithm A) as assigned value"
                       if src.startswith("Robust") else "a reference value as assigned value")
                    + " and z, z′, ζ and Eₙ scores.")
        refs.append("iso13528")
    if has("precision experiment", "repeatability", "reproducibility"):
        bits.append("Repeatability and reproducibility were estimated according to ISO 5725-2, with Mandel's h and "
                    "k statistics and Cochran's test for laboratory consistency.")
        refs.append("iso5725")
    return " ".join(bits), refs


def clean(text):
    return re.sub(r"\s+", " ", text).strip()
