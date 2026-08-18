# print renders the locked cli output

    Code
      print(suppressWarnings(cier_find_cutoff(scores)))
    Output
      -- cier cutoffs ----------------------------------------------------------------
      7 rules on 2 score columns: 15 cutoffs over 60 respondents (one per tail, so a
      two-sided index takes two).
      cier_longstring [upper tail]
        percentile  share 0.05     cut 16.55      flags 3 / 60 (5.0%)
        fixed       frac 0.5       cut 22         flags 3 / 60 (5.0%)
        mad         --             cut 9.189      flags 5 / 60 (8.3%)
        adjbox      --             cut 15.69      flags 4 / 60 (6.7%)
        Spread: 3 (5.0%, percentile) to 5 (8.3%, mad) of 60, across the 4 cuts that resolved.
        No cutoff: chord -- the scores take only 12 distinct values; kneedle -- the
          scores take only 12 distinct values; max_gap -- the scores take only 12
          distinct values.
      cier_irv [both tails, one cutoff each; share 0.05 splits to 0.025 per tail]
        percentile  upper  share 0.025    cut 1.716      flags 2 / 60 (3.3%)
        percentile  lower  share 0.025    cut 0.3015     flags 3 / 60 (5.0%)   2 score exactly on the cut; without them, 1
        Spread: 2 (3.3%, percentile (upper)) to 3 (5.0%, percentile (lower)) of 60, across the 2 cuts that resolved.
        Watch: percentile (lower) -- share 0.025 falls between the two burdens any
          threshold can reach, because respondents are tied on the cut. Both bounds
          are on the record as `n_flagged` and `n_tied`; cier reports them rather
          than splitting a tie at random.
        No cutoff: mad (upper) -- the cutoff (2.61) is outside the attainable range,
          1.29x the attainable maximum of 2.023; mad (lower) -- the cutoff (-0.5467)
          is outside the attainable range, past an attainable minimum of 0; adjbox
          (upper) -- the cutoff (2.572) is outside the attainable range, 1.27x the
          attainable maximum of 2.023; adjbox (lower) -- the cutoff (-0.02135) is
          outside the attainable range, past an attainable minimum of 0; max_gap
          (upper) -- too few scores reach the upper decile; max_gap (lower) -- too
          few scores reach the upper decile.
      Never asked, for want of an input this call cannot supply (`$refusals`):
        conformal, on 1 score column: no calibration sample was supplied; pass one
          clean sample's scores on this index's own scale as `calib`.
        literal, on 1 score column: no threshold was supplied and this index
          registers no published one; pass the number as `cier_cutoff("literal",
          value = )`.
      What each rule promises (`$cutoffs$promises`):
        percentile: Promises your workload, and nothing else. It cuts this share of
          the sample whatever its quality, so it can never flag nobody and says
          nothing about who is careless. Its level is a REVIEW BUDGET (`share`) and
          controls no error rate.
        fixed: Promises the published number, verbatim, so your burden is comparable
          with the studies that used it -- assuming the number transfers to your
          questionnaire. Its level is a MULTIPLIER (`frac`) on the item count of the
          block being scored, so it moves with the instrument and not with the
          sample.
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
      

# summary reads by rule where print reads by column

    Code
      summary(cuts)
    Output
      -- cier cutoffs (summary) ------------------------------------------------------
      7 rules on 2 score columns: 6 of 15 cuts resolved over 60 respondents.
      By rule, over the score columns it could cut:
        percentile  upper  cut 2 / 2   cutoff 1.716 to 16.55   flags 2 to 3, tied 0
        percentile  lower  cut 1 / 1   cutoff 0.3015   flags 3, tied 2
        fixed       upper  cut 1 / 1   cutoff 22   flags 3, tied 0
        chord       upper  cut none of 1 column
        kneedle     upper  cut none of 1 column
        mad         upper  cut 1 / 2   cutoff 9.189   flags 5, tied 0
        mad         lower  cut none of 1 column
        adjbox      upper  cut 1 / 2   cutoff 15.69   flags 4, tied 0
        adjbox      lower  cut none of 1 column
        max_gap     upper  cut none of 2 columns
        max_gap     lower  cut none of 1 column
        No cutoff: chord (upper) -- the scores take only 12 distinct values; kneedle
          (upper) -- the scores take only 12 distinct values; max_gap (upper) -- the
          scores take only 12 distinct values; mad (upper) -- the cutoff (2.61) is
          outside the attainable range, 1.29x the attainable maximum of 2.023; mad
          (lower) -- the cutoff (-0.5467) is outside the attainable range, past an
          attainable minimum of 0; adjbox (upper) -- the cutoff (2.572) is outside
          the attainable range, 1.27x the attainable maximum of 2.023; adjbox (lower)
          -- the cutoff (-0.02135) is outside the attainable range, past an
          attainable minimum of 0; max_gap (upper) -- too few scores reach the upper
          decile; max_gap (lower) -- too few scores reach the upper decile.
      Never asked, for want of an input this call cannot supply (`$refusals`):
        conformal, on 1 score column: no calibration sample was supplied; pass one
          clean sample's scores on this index's own scale as `calib`.
        literal, on 1 score column: no threshold was supplied and this index
          registers no published one; pass the number as `cier_cutoff("literal",
          value = )`.
      What each rule promises (`$cutoffs$promises`):
        percentile: Promises your workload, and nothing else. It cuts this share of
          the sample whatever its quality, so it can never flag nobody and says
          nothing about who is careless. Its level is a REVIEW BUDGET (`share`) and
          controls no error rate.
        fixed: Promises the published number, verbatim, so your burden is comparable
          with the studies that used it -- assuming the number transfers to your
          questionnaire. Its level is a MULTIPLIER (`frac`) on the item count of the
          block being scored, so it moves with the instrument and not with the
          sample.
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
      

