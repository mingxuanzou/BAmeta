# Williams example provenance

`williams2026.csv` preserves the saved study-level reconstruction used in the
BAMA manuscript. There are 15 open-label TAD studies and 8 PAT studies;
the three-arm Arns et al. (2016) trial is excluded. The groups are analysed
separately. Negative HAM-D changes indicate improvement.

Source: Williams, Z. J., Barnett, H., and Szigeti, B. (2026),
*Psychedelic therapy vs antidepressants for the treatment of depression under
equal unblinding conditions: a systematic review and meta-analysis*,
JAMA Psychiatry, Figure 2A.

The displayed posterior medians are used as estimates. Standard errors were
approximated by the displayed 95% credible-interval width divided by
`2 * qnorm(0.975)`. These are model-based within-arm changes, not raw independent
treatment-versus-control effect estimates. Treating them as independent
Gaussian study summaries is an illustrative approximation. The package does
not claim to reproduce the original Bayesian model or infer a direct PAT vs
TAD treatment contrast.

The numeric file is preserved from the existing BAMA analysis; no study values
were simulated or newly digitised for this package.

# Lumley network example provenance

`lumley2002.csv` contains the 16 published comparisons from Table II of
Thomas Lumley (2002), *Network meta-analysis for indirect treatment
comparisons*, Statistics in Medicine 21, 2313-2324.
[DOI 10.1002/sim.1201](https://doi.org/10.1002/sim.1201).

The outcome is mortality at 30 or 35 days after acute myocardial infarction.
`log_or` is the log odds ratio for the second treatment relative to the
first. The table supplies its standard error `se`. The row numbers preserve
the order of Table II. The six treatment names use consistent spelling
throughout the example.

The first three rows belong to ISIS-3. Its third contrast is the second
minus the first, so `lumley_data()` retains rows 1 and 2 as a single
two-dimensional observation. The sampling covariance between them is
`(se[1]^2 + se[2]^2 - se[3]^2) / 2`. Each of the remaining 13 trials
contributes one independent row. This gives 14 trials, 15 contrast rows,
six treatments and 10 residual degrees of freedom. All calculations use
the precision of the published summary statistics.
