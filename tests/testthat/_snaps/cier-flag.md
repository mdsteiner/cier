# print renders the locked cli output, with and without a rule

    Code
      print(cier_flag(scores, cuts))
    Output
      -- cier flags ------------------------------------------------------------------
      4 score columns in 2 components, on 60 respondents, cut with "percentile".
      No combination rule named, so no verdict: the flag table is per score column.
      What each component contributed (`$votes`):
        straightlining           fired for 5, unresolved for 0   [cier_longstring, cier_irv and cier_lazr]
        cier_mahalanobis         fired for 3, unresolved for 0   [cier_mahalanobis]
        Which tail flagged, on the two-sided indices ($tail):
        cier_irv                 upper tail flagged 2, lower tail flagged 3
      i A flag is a review decision, not a diagnosis, and this says nothing about what removing these respondents would do to an estimate.
      

---

    Code
      print(cier_flag(scores, cuts, kappa = 2))
    Output
      -- cier flags ------------------------------------------------------------------
      4 score columns in 2 components, on 60 respondents, cut with "percentile".
      Rule: at least 2 of 2 components (kappa = 2). The denominator is all 2, for every respondent.
      Flagged 0 of 60 (0.0%); cleared 60; undetermined 0 (0.0%).
      What each component contributed (`$votes`):
        straightlining           fired for 5, unresolved for 0   [cier_longstring, cier_irv and cier_lazr]
        cier_mahalanobis         fired for 3, unresolved for 0   [cier_mahalanobis]
        Which tail flagged, on the two-sided indices ($tail):
        cier_irv                 upper tail flagged 2, lower tail flagged 3
      i A flag is a review decision, not a diagnosis, and this says nothing about what removing these respondents would do to an estimate.
      

---

    Code
      print(cier_flag(scores, cuts, rule = "joint"))
    Output
      -- cier flags ------------------------------------------------------------------
      4 score columns in 2 components, on 60 respondents, cut with "percentile".
      Rule: the top 5.0% by component count (joint review budget), ties broken by the most extreme standardised score and taken whole.
      Flagged 3 of 60 (5.0%); cleared 57; undetermined 0 (0.0%).
      What each component contributed (`$votes`):
        straightlining           fired for 5, unresolved for 0   [cier_longstring, cier_irv and cier_lazr]
        cier_mahalanobis         fired for 3, unresolved for 0   [cier_mahalanobis]
        Which tail flagged, on the two-sided indices ($tail):
        cier_irv                 upper tail flagged 2, lower tail flagged 3
      i A flag is a review decision, not a diagnosis, and this says nothing about what removing these respondents would do to an estimate.
      

# summary gives the per-fence counts and the vote distribution

    Code
      summary(flags)
    Output
      -- cier flags (summary) --------------------------------------------------------
      5 fences on 4 score columns in 2 components, over 60 respondents, cut with
      "percentile".
      What each fence cut and did (`$columns`):
        cier_longstring          upper  cut 16.55      flagged 3, cleared 57, not evaluated 0
        cier_irv                 upper  cut 1.716      flagged 2, cleared 58, not evaluated 0
        cier_irv                 lower  cut 0.3015     flagged 3, cleared 57, not evaluated 0
        cier_mahalanobis         upper  cut 52.77      flagged 3, cleared 57, not evaluated 0
        cier_lazr                upper  cut 0.7485     flagged 3, cleared 57, not evaluated 0
      How many components flagged each respondent (`$evidence$n_positive`):
        0: 52 (86.7%) | 1: 8 (13.3%) | 2: 0 (0.0%)
      Rule: at least 2 of 2 components (kappa = 2). The denominator is all 2, for every respondent.
      Flagged 0 of 60 (0.0%); cleared 60; undetermined 0 (0.0%).
      i A flag is a review decision, not a diagnosis, and this says nothing about what removing these respondents would do to an estimate.
      

