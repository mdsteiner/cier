# print and summary render the locked cli output

    Code
      print(scores)
    Output
      -- cier scores -----------------------------------------------------------------
      4 methods on 60 respondents; no cutoff resolved.
        cier_longstring: 60 / 60 scored (100.0%)
        cier_irv: 60 / 60 scored (100.0%)
        cier_person_total: 59 / 60 scored (98.3%)
        cier_gnormed: 60 / 60 scored (100.0%)  [1 certified]
      Abstentions:
        cier_person_total: 1 -- no variance in this respondent's answers or in the matching item means
      Certified respondents were SCORED, not skipped, on a row that carried nothing
      for the index to read. Look at what it said about them in `$value`: that answer
      is a property of the index, not evidence about the respondent.
      i Scores in `$value`; `as.data.frame()` for the long form.
      

---

    Code
      summary(scores)
    Output
      -- cier scores (summary) -------------------------------------------------------
      4 columns on 60 respondents; direction, scoring unit and item count in
      brackets.
        cier_longstring [upper, survey, 20 items]  60 / 60 scored  |  min 2 | Q1 2 | median 3 | Q3 4 | max 20
        cier_irv [both, survey, 20 items]  60 / 60 scored  |  min 0 | Q1 0.718 | median 1.04 | Q3 1.42 | max 2.04
        cier_person_total [lower, survey, 20 items]  59 / 60 scored  |  min -0.231 | Q1 0.194 | median 0.468 | Q3 0.73 | max 0.856
        cier_gnormed [upper, survey, 20 items]  60 / 60 scored  |  min 0.0203 | Q1 0.0985 | median 0.144 | Q3 0.22 | max 0.521
      Abstentions, by cause:
        cier_person_total: 1 -- no variance in this respondent's answers or in the matching item means
      Certified (scored, not skipped, on a row that carried nothing for the index to
      read):
        cier_gnormed: 1
      i A score is not a verdict: cutting it is a separate decision.
      

# print says so when a method could evaluate nobody

    Code
      print(out)
    Output
      -- cier scores -----------------------------------------------------------------
      1 method on 120 respondents; no cutoff resolved.
        cier_psychsyn: 0 / 120 scored (0.0%)
      Abstentions:
        cier_psychsyn: 120 -- only 1 pair clears critical_r; a within-person correlation needs 3 here (`min_pairs`)
      Pair evidence, per method:
        cier_psychsyn: 1 pair of 946 candidates (critical_r 0.6); strongest in-tail r
          0.642
      i Scores in `$value`; `as.data.frame()` for the long form.
      

# print and summary render a scale record per method, not per column

    Code
      print(scores)
    Output
      -- cier scores -----------------------------------------------------------------
      3 methods x 8 scales = 24 columns on 40 respondents; no cutoff resolved.
        cier_irv: 8 / 8 scales scored, 320 / 320 respondent-cells; 2-43 items
        cier_mahalanobis: 7 / 8 scales scored, 280 / 320 respondent-cells; 2-20 items scored, 43-43 not
        cier_ht: 7 / 8 scales scored, 278 / 320 respondent-cells; 3-43 items scored, 2-2 not
      Abstentions:
        cier_mahalanobis: 1 scale, 40 respondent-cells -- the covariance is underdetermined: 40 respondents for 43 items, where the distances need at least 45
        cier_ht: 1 scale, 40 respondent-cells -- fewer than three items (2); person scalability is a ratio over item pairs and two items leave one
        cier_ht: 2 scales, 2 respondent-cells -- no variance in this respondent's keyed answers
      Mahalanobis range: over 8 columns the usable range runs 0.907x
        (cier_mahalanobis@s43) to 19.5x (cier_mahalanobis@s02), against one ceiling
        of 38 -- (n-1)^2/n does not move with the item count, only the expectation
        does. Per column in summary() and `$diagnostics`.
        The compression is an artefact of n, not a property of the index. Report it
        with its n.
      i Scores in `$value`; `as.data.frame()` for the long form.
      

---

    Code
      summary(scores)
    Output
      -- cier scores (summary) -------------------------------------------------------
      24 columns on 40 respondents; direction, scoring unit and item count in
      brackets.
        cier_irv@s02 [both, scale, 2 items]  40 / 40 scored  |  min 0 | Q1 0 | median 0.707 | Q3 1.41 | max 2.83
        cier_irv@s03 [both, scale, 3 items]  40 / 40 scored  |  min 0 | Q1 0.894 | median 1.15 | Q3 1.53 | max 2.31
        cier_irv@s04 [both, scale, 4 items]  40 / 40 scored  |  min 0 | Q1 0.989 | median 1.29 | Q3 1.55 | max 1.91
        cier_irv@s05 [both, scale, 5 items]  40 / 40 scored  |  min 0.447 | Q1 1.07 | median 1.32 | Q3 1.64 | max 2
        cier_irv@s08 [both, scale, 8 items]  40 / 40 scored  |  min 0.916 | Q1 1.23 | median 1.46 | Q3 1.55 | max 1.85
        cier_irv@s12 [both, scale, 12 items]  40 / 40 scored  |  min 1.06 | Q1 1.34 | median 1.49 | Q3 1.6 | max 1.78
        cier_irv@s20 [both, scale, 20 items]  40 / 40 scored  |  min 1.2 | Q1 1.33 | median 1.42 | Q3 1.52 | max 1.73
        cier_irv@s43 [both, scale, 43 items]  40 / 40 scored  |  min 1.21 | Q1 1.36 | median 1.43 | Q3 1.49 | max 1.67
        cier_mahalanobis@s02 [upper, scale, 2 items]  40 / 40 scored  |  min 0.334 | Q1 0.888 | median 1.77 | Q3 2.63 | max 5.02
        cier_mahalanobis@s03 [upper, scale, 3 items]  40 / 40 scored  |  min 0.194 | Q1 2.03 | median 2.53 | Q3 3.82 | max 6.77
        cier_mahalanobis@s04 [upper, scale, 4 items]  40 / 40 scored  |  min 0.706 | Q1 2.6 | median 4.37 | Q3 4.93 | max 7.11
        cier_mahalanobis@s05 [upper, scale, 5 items]  40 / 40 scored  |  min 1.91 | Q1 3.54 | median 4.21 | Q3 5.49 | max 11.8
        cier_mahalanobis@s08 [upper, scale, 8 items]  40 / 40 scored  |  min 3.72 | Q1 6.38 | median 7.47 | Q3 9.45 | max 14.4
        cier_mahalanobis@s12 [upper, scale, 12 items]  40 / 40 scored  |  min 6.87 | Q1 9.9 | median 11 | Q3 14.1 | max 19.6
        cier_mahalanobis@s20 [upper, scale, 20 items]  40 / 40 scored  |  min 10.3 | Q1 17.2 | median 19.9 | Q3 20.9 | max 25.6
        cier_ht@s03 [lower, scale, 3 items]  39 / 40 scored  |  min -0.333 | Q1 -0.154 | median 0.0911 | Q3 0.212 | max 0.272
        cier_ht@s04 [lower, scale, 4 items]  39 / 40 scored  |  min -0.319 | Q1 -0.0263 | median 0.0826 | Q3 0.213 | max 0.374
        cier_ht@s05 [lower, scale, 5 items]  40 / 40 scored  |  min -0.11 | Q1 -0.0591 | median -0.018 | Q3 -0.00298 | max 0.0257
        cier_ht@s08 [lower, scale, 8 items]  40 / 40 scored  |  min -0.138 | Q1 -0.0522 | median -0.00179 | Q3 0.0432 | max 0.089
        cier_ht@s12 [lower, scale, 12 items]  40 / 40 scored  |  min -0.114 | Q1 -0.0348 | median 0.00186 | Q3 0.0346 | max 0.114
        cier_ht@s20 [lower, scale, 20 items]  40 / 40 scored  |  min -0.0968 | Q1 -0.0248 | median 0.000397 | Q3 0.0278 | max 0.0958
        cier_ht@s43 [lower, scale, 43 items]  40 / 40 scored  |  min -0.0604 | Q1 -0.0213 | median -0.00536 | Q3 0.00248 | max 0.016
      2 of 24 columns scored nobody and have no distribution to quote; their causes
      are below.
      Abstentions, by cause:
        cier_mahalanobis: 1 scale, 40 respondent-cells -- the covariance is underdetermined: 40 respondents for 43 items, where the distances need at least 45
        cier_ht: 1 scale, 40 respondent-cells -- fewer than three items (2); person scalability is a ratio over item pairs and two items leave one
        cier_ht: 2 scales, 2 respondent-cells -- no variance in this respondent's keyed answers
      Mahalanobis range, per column:
        cier_mahalanobis@s02: n/J = 40/2 = 20; max observed D^2 5.02 against a ceiling of 38 and an expectation of 1.95 -- a usable range of 19.5x.
        cier_mahalanobis@s03: n/J = 40/3 = 13.3; max observed D^2 6.77 against a ceiling of 38 and an expectation of 2.92 -- a usable range of 13x.
        cier_mahalanobis@s04: n/J = 40/4 = 10; max observed D^2 7.11 against a ceiling of 38 and an expectation of 3.9 -- a usable range of 9.75x.
        cier_mahalanobis@s05: n/J = 40/5 = 8; max observed D^2 11.8 against a ceiling of 38 and an expectation of 4.88 -- a usable range of 7.8x.
        cier_mahalanobis@s08: n/J = 40/8 = 5; max observed D^2 14.4 against a ceiling of 38 and an expectation of 7.8 -- a usable range of 4.88x.
        cier_mahalanobis@s12: n/J = 40/12 = 3.33; max observed D^2 19.6 against a ceiling of 38 and an expectation of 11.7 -- a usable range of 3.25x.
        cier_mahalanobis@s20: n/J = 40/20 = 2; max observed D^2 25.6 against a ceiling of 38 and an expectation of 19.5 -- a usable range of 1.95x.
        cier_mahalanobis@s43: n/J = 40/43 = 0.93; max observed D^2 NA against a ceiling of 38 and an expectation of 41.9 -- a usable range of 0.907x.
        The compression is an artefact of n, not a property of the index. Report it
        with its n.
      i A score is not a verdict: cutting it is a separate decision.
      

