# print renders the locked cli summary (deterministic PR)

    Code
      print(out)
    Output
      -- cier_personal_reliability ---------------------------------------------------
      Direction: upper -- higher values flag carelessness.
      Cutoff: 1 -- respondents with value >= 1 are flagged.
      Cutoff method: 95th sample percentile (share = 0.05).
      Flagged: 12 of 23 scored respondents (52.2%).
      Tie mass at the cutoff: 12 of 23 scored, flagged; tie = "strict" would flag 12
      fewer.
      Abstained: 1 (no score).
      i Per-respondent scores in `$value`, flags in `$flagged`.
      

# print reports abstaining respondents on their own line (PR)

    Code
      print(out)
    Output
      -- cier_personal_reliability ---------------------------------------------------
      Direction: upper -- higher values flag carelessness.
      Cutoff: 1 -- respondents with value >= 1 are flagged.
      Cutoff method: 95th sample percentile (share = 0.05).
      Flagged: 12 of 23 scored respondents (52.2%).
      Tie mass at the cutoff: 12 of 23 scored, flagged; tie = "strict" would flag 12
      fewer.
      Abstained: 2 (no score).
      i Per-respondent scores in `$value`, flags in `$flagged`.
      

