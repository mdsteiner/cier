# print reads all three order branches

    Code
      print(cier_prepare(responses, items))
    Output
      -- cier_data -------------------------------------------------------------------
      Indices this data can support: 12 of 14, over 40 respondents x 20 items.
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 79 cells over 12 indices.
        13 eligible, 8 ruled out, 58 undecided.
        cier_mahalanobis: no cell is well defined -- a 20 x 20 covariance estimated
          from 40 respondents is ill-conditioned (R-DIM wants n >= 100), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Per scale (176 more cells, over 7 indices x 4 scales): 40 eligible, 0 ruled
        out, 136 undecided. Scored with `cier_score(by = "scale")`, each rule is
        answered on the scale's own item count and the scale's own scores rather than
        the survey's.
        cier_mahalanobis is refused by R-DIM over the whole instrument and clears it
          on 4 of the 4 item scales, each judged on its own item count. That is what
          `cier_score(by = "scale")` recovers.
      
      Review budgets at n = 40:
        share = 0.01 cuts nothing at this n: 0.01 needs 100 finite scores.
        share = 0.025, 0.05 and 0.1 resolve; the smallest that resolves is 0.025 (1 /
          40).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Response options: 5 on every item.
        Keying: 10 forward, 10 reverse-keyed, reflected onto the trait direction in
          `$keyed`.
        Item scales: 4, of which 4 carry two or more items.
        Administration order: not recorded -- cier reads the COLUMN order as the
          order the items were administered, and cier_longstring,
          cier_autocorrelation and cier_lazr score that sequence. Record it with an
          integer `order` column on `items`, or in `order` itself, if you have it. If
          presentation was randomised and you did not record it, declare `order =
          "lost"`: scoring the stored column order then counts runs no respondent
          saw.
        Layout: interleaving 0.000. Computed for these 4 scales: 0.000 with each
          presented as one contiguous block, 1.000 the most any layout of them
          attains, and 0.750 under randomisation -- a counterfactual for this design,
          which randomised nothing.
        Expected share corrupted by a careless span, per scale: 0.150 (A) to 0.900
          (D), a 6.0-fold spread, under an onset uniform over positions 1..20, up to
          the last scored item.
        Missing responses: none.
      

---

    Code
      print(cier_prepare(responses, items, order = mask))
    Output
      -- cier_data -------------------------------------------------------------------
      Indices this data can support: 12 of 14, over 40 respondents x 20 items.
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 79 cells over 12 indices.
        13 eligible, 8 ruled out, 58 undecided.
        cier_mahalanobis: no cell is well defined -- a 20 x 20 covariance estimated
          from 40 respondents is ill-conditioned (R-DIM wants n >= 100), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Per scale (176 more cells, over 7 indices x 4 scales): 40 eligible, 0 ruled
        out, 136 undecided. Scored with `cier_score(by = "scale")`, each rule is
        answered on the scale's own item count and the scale's own scores rather than
        the survey's.
        cier_mahalanobis is refused by R-DIM over the whole instrument and clears it
          on 4 of the 4 item scales, each judged on its own item count. That is what
          `cier_score(by = "scale")` recovers.
      
      Review budgets at n = 40:
        share = 0.01 cuts nothing at this n: 0.01 needs 100 finite scores.
        share = 0.025, 0.05 and 0.1 resolve; the smallest that resolves is 0.025 (1 /
          40).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Response options: 5 on every item.
        Keying: 10 forward, 10 reverse-keyed, reflected onto the trait direction in
          `$keyed`.
        Item scales: 4, of which 4 carry two or more items.
        Administration order: recorded -- one order per respondent, matched to 15 of
          20 response columns by name. The sequence ran to 22 slots, so 7 of them no
          scored column claims -- and an answer nobody exported cannot be asserted to
          have carried a run on, so those BREAK a run rather than continue one. 2
          respondents are missing a position the rest of the sample records, so
          cier_longstring, cier_autocorrelation and cier_lazr abstain for them and
          for nobody else.
        Layout: interleaving 0.000. Computed for these 3 scales: 0.000 with each
          presented as one contiguous block, 1.000 the most any layout of them
          attains, and 0.000 under randomisation within the 3 position blocks this
          order shows, since scales in different blocks are never adjacent.
        Expected share corrupted by a careless span: not reported -- E[e_s] is
          bounded rather than identified where whole columns record no position,
          since its denominator is the last scored position.
        Taken over the 15 items with a recorded position and the 38 respondents
          recording all of them.
        Respondent 1 saw, in order: q1, q2, q4, q5, q6, q7, ... (14 items). If that
          is not the sequence they saw, `order` is transposed -- each entry is read
          as the POSITION its item was shown at, not as the item shown at that
          position.
        Missing responses: none.
      

---

    Code
      print(cier_prepare(responses, items, order = "lost"))
    Output
      -- cier_data -------------------------------------------------------------------
      Presentation was randomised and not recorded, so the indices that read the
        response sequence cannot be scored on this data at all.
      
      Indices this data can support: 9 of 14, over 40 respondents x 20 items.
        cier_longstring            no -- administration order randomised and not
                                         recorded (order = "lost")
        cier_autocorrelation       no -- administration order randomised and not
                                         recorded (order = "lost")
        cier_lazr                  no -- administration order randomised and not
                                         recorded (order = "lost")
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 58 cells over 9 indices.
        10 eligible, 8 ruled out, 40 undecided.
        cier_mahalanobis: no cell is well defined -- a 20 x 20 covariance estimated
          from 40 respondents is ill-conditioned (R-DIM wants n >= 100), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Per scale (176 more cells, over 7 indices x 4 scales): 40 eligible, 0 ruled
        out, 136 undecided. Scored with `cier_score(by = "scale")`, each rule is
        answered on the scale's own item count and the scale's own scores rather than
        the survey's.
        cier_mahalanobis is refused by R-DIM over the whole instrument and clears it
          on 4 of the 4 item scales, each judged on its own item count. That is what
          `cier_score(by = "scale")` recovers.
      
      Review budgets at n = 40:
        share = 0.01 cuts nothing at this n: 0.01 needs 100 finite scores.
        share = 0.025, 0.05 and 0.1 resolve; the smallest that resolves is 0.025 (1 /
          40).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Response options: 5 on every item.
        Keying: 10 forward, 10 reverse-keyed, reflected onto the trait direction in
          `$keyed`.
        Item scales: 4, of which 4 carry two or more items.
        Administration order: randomised and never recorded, as declared. There is no
          sequence to score, and no layout to report from one.
        Missing responses: none.
      

