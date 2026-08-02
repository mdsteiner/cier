# print renders the locked cli summary (no abstention)

    Code
      print(cier_longstring(x))
    Output
      -- cier_longstring -------------------------------------------------------------
      Direction: upper -- higher values flag carelessness.
      Cutoff: 3 -- respondents with value >= 3 are flagged.
      Cutoff method: fixed fraction 0.5 of the item count.
      Flagged: 3 of 6 scored respondents (50.0%).
      Tie mass at the cutoff: 1 of 6 scored, flagged; tie = "strict" would flag 1
      fewer.
      i Per-respondent scores in `$value`, flags in `$flagged`.
      

# print reports abstaining respondents on their own line

    Code
      print(cier_longstring(x))
    Output
      -- cier_longstring -------------------------------------------------------------
      Direction: upper -- higher values flag carelessness.
      Cutoff: 3 -- respondents with value >= 3 are flagged.
      Cutoff method: fixed fraction 0.5 of the item count.
      Flagged: 3 of 5 scored respondents (60.0%).
      Tie mass at the cutoff: 1 of 5 scored, flagged; tie = "strict" would flag 1
      fewer.
      Abstained: 1 (no score).
      i Per-respondent scores in `$value`, flags in `$flagged`.
      

