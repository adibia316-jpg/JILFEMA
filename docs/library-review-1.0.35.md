# MS/MS library review for JILFEMA 1.0.35

## Findings and corrections

| Problem found | Change | What to check |
| --- | --- | --- |
| Selecting unweighted entropy still ran weighted scoring because “unweighted” contains “weighted” | Use explicit method selection | Repeat earlier unweighted searches. The corrected scores can differ |
| Annotation could borrow a precursor up to 0.02 Da away even when the requested ppm window was narrower | Use the requested precursor and RT tolerances | Review the acquired precursor metadata and mass calibration |
| Empty compound names could match empty reference names | Require an actual identity, and reject conflicting recorded InChIKeys or adducts | Confirm identity metadata in imported libraries |
| Batch output kept only one reference and omitted no-match scans | Retain alternative candidates and a separate per-scan outcome table | Inspect close alternatives and unsearched spectra |
| Deduplicating on compound name hid repeated chromatographic peaks | Retain file-local spectrum index, scan, RT and function | A compound can appear in more than one peak or scan |
| Changing the file or settings could leave old batch results on screen | Compare the current input fingerprint before displaying stored results | Run Search all after changes |
| Mirror plots showed unprocessed spectra although scoring removed peaks | Default to scored peaks and offer original spectra | Check noise removal, merged fragments and precursor-region exclusion |
| Reference records retained citations but the hit table discarded them | Carry source, URL, reference, authors and licence into exports | Imported records can still have missing provenance |

## Updated displays

These screenshots use synthetic reference and query spectra to verify the interface. They do not represent measured chemistry.

![Scored query and reference spectrum](progress/1.0.35-library-mirror.png)

![Batch outcomes, repeated candidate names and alternatives](progress/1.0.35-library-outcomes.png)

Single-spectrum search also exports a JSON record containing the original query peaks, preparation and matching settings, and candidate reference metadata. Keep it with the original acquisition and the library release.

## Remaining weaknesses and recommendations

1. Validate searches on measured standards, blanks and mixtures across collision energies. Determine score and matched-fragment cutoffs before applying them to unknowns. No false-discovery rate has been established. A score of 0.9 is not a 90% probability of identity.
2. Use suitable LC-MS/MS reference spectra and retain their release, source, ionisation, instrument, adduct, charge and collision energy. The app currently searches by precursor window and polarity and reports the recorded collision energy. It does not automatically harmonise collision energies, resolve stereoisomers or reject every incompatible reference type.
3. For MSᴱ, inspect co-elution and precursor-fragment association. Shared fragments from co-eluting compounds remain a limitation. An isolated-precursor DDA match and a mixed all-ions spectrum carry different evidence. Validate the fragment-extraction workflow on your own acquisitions.
4. Review the precursor exclusion for multiply charged spectra. The adjustable 1.6 Da default follows the existing processing behaviour and is not appropriate for every charge state or fragmentation pattern. Both tolerances represent a half-width around the mass.
5. The scoring implementation normalises cleaned intensities, removes noise and merges peaks within twice the fragment tolerance. The cosine implementation uses square-root intensities and m/z-ordered one-to-one matching. Its values are not interchangeable with NIST scores or every cosine implementation in other software.
6. Searches return the best reference spectra. Repeated references for one structure can occupy multiple positions. Cross-library structure consensus, automatic isomer resolution and calibrated identification probabilities remain future work.
7. Installed libraries are loaded into memory and the single-spectrum search refreshes when controls change. Large collections still need performance validation. No large reference collection is bundled into this ZIP. Batch fingerprints use query values and library file metadata. Reinstallation is detected, but this is not a signed library provenance system.

## Verification

The new regression checks compare unweighted entropy with an independent Jensen–Shannon calculation, verify that weighted scoring differs, preserve unmatched/invalid scans and repeated scan labels, check file/control invalidation, reject conflicting compound identities and test precursor selection. UI checks cover scored mirrors, invalid input and stale batch results. Existing MS tools, spectrum display, vendor screening and audit tests are also used.

Real Waters/Agilent batches and native Windows, Mac and iPad runtime checks remain outstanding. No licensed NIST data was added or tested.
