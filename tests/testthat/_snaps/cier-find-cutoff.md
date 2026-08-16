# print renders the locked cli output

    Code
      print(suppressWarnings(cier_find_cutoff(scores)))
    Output
      -- cier cutoffs ----------------------------------------------------------------
      6 rules on 2 score columns = 10 cutoffs, over 60 respondents.
      cier_longstring [upper tail]
        percentile  share 0.05     cut 16.55      flags 3 / 60 (5.0%)
        mad         --             cut 9.189      flags 5 / 60 (8.3%)
        adjbox      --             cut 15.69      flags 4 / 60 (6.7%)
        Spread: 3 (5.0%, percentile) to 5 (8.3%, mad) of 60, across the 3 rules that cut.
        No cutoff: chord -- the scores take only 12 distinct values; kneedle -- the
          scores take only 12 distinct values; max_gap -- the scores take only 12
          distinct values.
      cier_irv [lower tail]
        percentile  share 0.05     cut 0.5554     flags 3 / 60 (5.0%)
        mad         --             cut -0.5467    flags 0 / 60 (0.0%)
        adjbox      --             cut -0.02135   flags 0 / 60 (0.0%)
        Spread: 0 (0.0%, mad) to 3 (5.0%, percentile) of 60, across the 3 rules that cut.
        No cutoff: max_gap -- too few scores reach the upper decile.
      Never asked, for want of an input this call cannot supply (`$refusals`):
        conformal, on 2 score columns: no calibration sample was supplied; pass one
          clean sample's scores on this index's own scale as `calib`.
      What each rule promises (`$cutoffs$promises`):
        percentile: Promises your workload, and nothing else. It cuts this share of
          the sample whatever its quality, so it can never flag nobody and says
          nothing about who is careless. Its level is a REVIEW BUDGET (`share`) and
          controls no error rate.
        chord: Promises a visible break between two groups, assuming there is one to
          find. It takes no level: the cut comes from the shape of the scores.
        kneedle: Promises a visible break between two groups, assuming there is one
          to find. It takes no level: the cut comes from the shape of the scores.
        mad: Promises unusual relative to the bulk of this sample, assuming that bulk
          is careful and roughly unimodal. On a clean sample it often flags nobody.
          It takes no level: the cut comes from the shape of the scores.
        adjbox: Promises unusual relative to the bulk of this sample, assuming that
          bulk is careful and roughly unimodal. On a clean sample it often flags
          nobody. It takes no level: the cut comes from the shape of the scores.
        max_gap: Promises a visible break between two groups, assuming there is one
          to find. It takes no level: the cut comes from the shape of the scores.
      i A burden is not a verdict: this says how many people a rule would remove and how far the rules disagree, and nothing about what removing them would do to an estimate.
      

