# print renders the locked cli summary (upper direction)

    Code
      print(out)
    Output
      -- cier_even_odd ---------------------------------------------------------------
      Direction: upper -- higher values flag carelessness.
      Cutoff: 1 -- respondents with value >= 1 are flagged.
      Cutoff method: 95th sample percentile (share = 0.05).
      Flagged: 11 of 24 scored respondents (45.8%).
      Tie mass at the cutoff: 11 of 24 scored, flagged; tie = "strict" would flag 11
      fewer.
      i Per-respondent scores in `$value`, flags in `$flagged`.
      

# print reports abstaining respondents on their own line

    Code
      print(out)
    Output
      -- cier_even_odd ---------------------------------------------------------------
      Direction: upper -- higher values flag carelessness.
      Cutoff: 1 -- respondents with value >= 1 are flagged.
      Cutoff method: 95th sample percentile (share = 0.05).
      Flagged: 11 of 24 scored respondents (45.8%).
      Tie mass at the cutoff: 11 of 24 scored, flagged; tie = "strict" would flag 11
      fewer.
      Abstained: 1 (no score).
      i Per-respondent scores in `$value`, flags in `$flagged`.
      

