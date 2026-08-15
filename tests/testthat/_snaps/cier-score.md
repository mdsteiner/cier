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
        cier_person_total: 1 -- no score for this respondent
      Certified respondents were SCORED, not skipped, on a row that carried nothing
      for the index to read. Look at what it said about them in `$value`: that answer
      is a property of the index, not evidence about the respondent.
      i Scores in `$value`; `as.data.frame()` for the long form.
      

---

    Code
      summary(scores)
    Output
      -- cier scores (summary) -------------------------------------------------------
      4 methods on 60 respondents; direction and scoring unit in brackets.
        cier_longstring [upper, survey]  60 / 60 scored  |  min 2 | Q1 2 | median 3 | Q3 4 | max 20
        cier_irv [lower, survey]  60 / 60 scored  |  min 0 | Q1 0.718 | median 1.04 | Q3 1.42 | max 2.04
        cier_person_total [lower, survey]  59 / 60 scored  |  min -0.231 | Q1 0.194 | median 0.468 | Q3 0.73 | max 0.856
        cier_gnormed [upper, survey]  60 / 60 scored  |  min 0.0203 | Q1 0.0985 | median 0.144 | Q3 0.22 | max 0.521
      Abstentions, by cause:
        cier_person_total: 1 -- no score for this respondent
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
        cier_psychsyn: 120 -- only 1 pair clear critical_r; a within-person correlation needs three
      i Scores in `$value`; `as.data.frame()` for the long form.
      

