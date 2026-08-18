# print leads with what the data can support

    Code
      print(cier_prepare(responses, mixed_items()))
    Output
      -- cier_data -------------------------------------------------------------------
      Indices this data can support: 7 of 14, over 120 respondents x 44 items.
        cier_irv                   no -- mixed response-category counts (the score
                                         pools raw values across items of unequal
                                         width)
        cier_even_odd              no -- mixed response-category counts (the score
                                         pools raw values across items of unequal
                                         width)
        cier_personal_reliability  no -- mixed response-category counts (the score
                                         pools raw values across items of unequal
                                         width)
        cier_person_total          no -- mixed response-category counts (the score
                                         pools raw values across items of unequal
                                         width)
        cier_gnormed               no -- mixed response-category counts (Gnormed
                                         scores a single Ncat)
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 55 cells over 7 indices.
        14 eligible, 9 ruled out, 32 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 120 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Per scale (177 more cells, over 7 indices x 4 scales): 58 eligible, 0 ruled
        out, 119 undecided. Scored with `cier_score(by = "scale")`, each rule is
        answered on the scale's own item count and the scale's own scores rather than
        the survey's.
        Recovered here: cier_irv, cier_person_total and cier_gnormed. Not computable
          over the whole instrument, but what withdrew them there is a property of
          the instrument rather than of a block, so `cier_score(by = "scale")`
          reaches them inside a scale that is free of it.
        cier_mahalanobis is refused by R-DIM over the whole instrument and clears it
          on 4 of the 4 item scales, each judged on its own item count. That is what
          `cier_score(by = "scale")` recovers.
      
      Review budgets at n = 120:
        share = 0.01, 0.025, 0.05 and 0.1 all resolve; the smallest that resolves is
          0.00833 (1 / 120).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Response options: 5 and 9 -- this battery MIXES response formats, which means
          different things to different indices (see the per-index note below).
        Keying: 22 forward, 22 reverse-keyed, reflected onto the trait direction in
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
        Expected share corrupted by a careless span, per scale: 0.136 (A) to 0.886
          (D), a 6.5-fold spread, under an onset uniform over positions 1..44, up to
          the last scored item.
        Missing responses: none.
      
      Mixed response formats, by index:
        cier_mahalanobis: unaffected -- the score does not change with a per-item
          change of range.
        cier_psychsyn, cier_psychant, cier_ht and cier_autocorrelation: pools raw
          response values across items, so the 9-option items carry more weight than
          the 5-option ones.
        cier_longstring and cier_lazr: reads response codes as symbols from one
          pooled alphabet, so a 5 on a 5-option item and a 5 on a 9-option item are
          the same symbol.
        cier_irv, cier_even_odd, cier_personal_reliability, cier_person_total and
          cier_gnormed: cannot be scored on a mixed battery at all.
        Score each same-format block in its own call to keep every index on the
          format it was validated for.
      

---

    Code
      print(cier_prepare(prep_responses(), prep_items()))
    Output
      -- cier_data -------------------------------------------------------------------
      Indices this data can support: 12 of 14, over 394 respondents x 44 items.
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 90 cells over 12 indices.
        27 eligible, 0 ruled out, 63 undecided.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Per scale (245 more cells, over 7 indices x 5 scales): 80 eligible, 0 ruled
        out, 165 undecided. Scored with `cier_score(by = "scale")`, each rule is
        answered on the scale's own item count and the scale's own scores rather than
        the survey's.
      
      Review budgets at n = 394:
        share = 0.01, 0.025, 0.05 and 0.1 all resolve; the smallest that resolves is
          0.00254 (1 / 394).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Response options: 5 on every item.
        Keying: 28 forward, 16 reverse-keyed, reflected onto the trait direction in
          `$keyed`.
        Item scales: 5, of which 5 carry two or more items.
        Administration order: not recorded -- cier reads the COLUMN order as the
          order the items were administered, and cier_longstring,
          cier_autocorrelation and cier_lazr score that sequence. Record it with an
          integer `order` column on `items`, or in `order` itself, if you have it. If
          presentation was randomised and you did not record it, declare `order =
          "lost"`: scoring the stored column order then counts runs no respondent
          saw.
        Layout: interleaving 0.974. Computed for these 5 scales: 0.000 with each
          presented as one contiguous block, 1.000 the most any layout of them
          attains, and 0.798 under randomisation -- a counterfactual for this design,
          which randomised nothing.
        Expected share corrupted by a careless span, per scale: 0.420 (EX) to 0.602
          (OP), a 1.4-fold spread, under an onset uniform over positions 1..44, up to
          the last scored item.
        Missing responses: none.
      

# print leads with a lost presentation order

    Code
      print(cier_prepare(prep_responses(1:120), prep_items(), order = "lost"))
    Output
      -- cier_data -------------------------------------------------------------------
      Presentation was randomised and not recorded, so the indices that read the
        response sequence cannot be scored on this data at all.
      
      Indices this data can support: 9 of 14, over 120 respondents x 44 items.
        cier_longstring            no -- administration order randomised and not
                                         recorded (order = "lost")
        cier_autocorrelation       no -- administration order randomised and not
                                         recorded (order = "lost")
        cier_lazr                  no -- administration order randomised and not
                                         recorded (order = "lost")
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 65 cells over 9 indices.
        17 eligible, 9 ruled out, 39 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 120 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Per scale (245 more cells, over 7 indices x 5 scales): 80 eligible, 0 ruled
        out, 165 undecided. Scored with `cier_score(by = "scale")`, each rule is
        answered on the scale's own item count and the scale's own scores rather than
        the survey's.
        cier_mahalanobis is refused by R-DIM over the whole instrument and clears it
          on 5 of the 5 item scales, each judged on its own item count. That is what
          `cier_score(by = "scale")` recovers.
      
      Review budgets at n = 120:
        share = 0.01, 0.025, 0.05 and 0.1 all resolve; the smallest that resolves is
          0.00833 (1 / 120).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Response options: 5 on every item.
        Keying: 28 forward, 16 reverse-keyed, reflected onto the trait direction in
          `$keyed`.
        Item scales: 5, of which 5 carry two or more items.
        Administration order: randomised and never recorded, as declared. There is no
          sequence to score, and no layout to report from one.
        Missing responses: none.
      

# print reads the first-contact path, where there is no items frame at all

    Code
      print(cier_prepare(prep_responses(1:120)))
    Output
      -- cier_data -------------------------------------------------------------------
      Indices this data can support: 8 of 14, over 120 respondents x 44 items.
        cier_even_odd              no -- needs item metadata (items = NULL)
        cier_personal_reliability  no -- needs item metadata (items = NULL)
        cier_gnormed               no -- needs item metadata (items = NULL)
        cier_ht                    no -- needs item metadata (items = NULL)
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 58 cells over 8 indices.
        14 eligible, 9 ruled out, 35 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 120 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Review budgets at n = 120:
        share = 0.01, 0.025, 0.05 and 0.1 all resolve; the smallest that resolves is
          0.00833 (1 / 120).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Item metadata: not supplied, so there is no keying, no scale map and no keyed
          matrix. An `items` frame -- one row per column of `responses`, carrying
          `scale`, `reverse_keyed` and `max` -- is what the indices above are waiting
          for.
        Response options: not declared (`items` carries no usable `max`), so whether
          this battery mixes response formats is unknown. Observed spans 4 and 5,
          which is a floor -- an option nobody chose narrows it.
        Administration order: not recorded -- cier reads the COLUMN order as the
          order the items were administered, and cier_longstring,
          cier_autocorrelation and cier_lazr score that sequence. Record it with an
          integer `order` column on `items`, or in `order` itself, if you have it. If
          presentation was randomised and you did not record it, declare `order =
          "lost"`: scoring the stored column order then counts runs no respondent
          saw.
        Layout: not reported -- item metadata declares no usable `scale` column.
        Missing responses: none.
      

# print reads the branches a complete, well-declared design never reaches

    Code
      print(cier_prepare(holed, ordered))
    Output
      -- cier_data -------------------------------------------------------------------
      Indices this data can support: 12 of 14, over 30 respondents x 44 items.
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
      
      Cutoff rules over the whole instrument (index x selector): 90 cells over 12 indices.
        24 eligible, 9 ruled out, 57 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 30 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Per scale (245 more cells, over 7 indices x 5 scales): 65 eligible, 45 ruled
        out, 135 undecided. Scored with `cier_score(by = "scale")`, each rule is
        answered on the scale's own item count and the scale's own scores rather than
        the survey's.
        cier_mahalanobis: ruled out on 5 of 5 scales (singular_or_illconditioned).
        cier_mahalanobis is refused by R-DIM over the whole instrument and clears it
          on 0 of the 5 item scales, each judged on its own item count. Scoring per
          scale does not recover it here.
      
      Review budgets at n = 30:
        share = 0.01 and 0.025 cut nothing at this n: 0.01 needs 100 finite scores
          and 0.025 needs 40 finite scores.
        share = 0.05 and 0.1 resolve; the smallest that resolves is 0.0333 (1 / 30).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Response options: 5 on every item.
        Keying: 28 forward, 16 reverse-keyed, reflected onto the trait direction in
          `$keyed`.
        Item scales: 5, of which 5 carry two or more items.
        Administration order: recorded -- one order shared by every respondent,
          recorded for every column.
        The columns are NOT in that order. cier scores the sequence it derives from
          the order, so cier_longstring, cier_autocorrelation and cier_lazr read it
          rather than the columns.
        Layout: interleaving 0.974. Computed for these 5 scales: 0.000 with each
          presented as one contiguous block, 1.000 the most any layout of them
          attains, and 0.798 under randomisation.
        Expected share corrupted by a careless span, per scale: 0.420 (OP) to 0.602
          (EX), a 1.4-fold spread, under an onset uniform over positions 1..44, up to
          the last scored item.
        Respondent 1 saw, in order: v_BFI_OP10, v_BFI_CON9_R, v_BFI_AG9, v_BFI_OP9_R,
          v_BFI_OP8, v_BFI_NEU9, ... (44 items). If that is not the sequence they
          saw, `order` is transposed -- each entry is read as the POSITION its item
          was shown at, not as the item shown at that position.
        Missing responses: 73 of 1320 cells (5.5%); 0 of 30 respondents complete,
          worst row 44 of 44; 1 respondent answered nothing, 1 item was answered by
          nobody.
      

---

    Code
      print(cier_prepare(prep_responses(1:30), prep_items()[1:5, ]))
    Condition
      Warning in `cier_prepare()`:
      The `items` frame cannot be read, so it was not used: item metadata has 5 rows for 44 items.
      x Scored without a scale map and without keying, so the methods needing either abstain.
      i Check `x$design$items` after preparing.
    Output
      -- cier_data -------------------------------------------------------------------
      Indices this data can support: 8 of 14, over 30 respondents x 44 items.
        cier_even_odd              no -- item metadata has 5 rows for 44 items
        cier_personal_reliability  no -- item metadata has 5 rows for 44 items
        cier_gnormed               no -- item metadata has 5 rows for 44 items
        cier_ht                    no -- item metadata has 5 rows for 44 items
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
        Fix the `items` frame before scoring: an index blocked by metadata raises a
          typed error rather than being skipped.
      
      Cutoff rules over the whole instrument (index x selector): 58 cells over 8 indices.
        14 eligible, 9 ruled out, 35 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 30 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score them and hand the values back as `scores`.
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the data.
      
      Review budgets at n = 30:
        share = 0.01 and 0.025 cut nothing at this n: 0.01 needs 100 finite scores
          and 0.025 needs 40 finite scores.
        share = 0.05 and 0.1 resolve; the smallest that resolves is 0.0333 (1 / 30).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      
      The design:
        Item metadata: unusable (item metadata has 5 rows for 44 items). The indices
          that read it will raise a typed error rather than be skipped.
        Response options: not declared (`items` carries no usable `max`), so whether
          this battery mixes response formats is unknown. Observed spans 3, 4 and 5,
          which is a floor -- an option nobody chose narrows it.
        Administration order: not recorded -- cier reads the COLUMN order as the
          order the items were administered, and cier_longstring,
          cier_autocorrelation and cier_lazr score that sequence. Record it with an
          integer `order` column on `items`, or in `order` itself, if you have it. If
          presentation was randomised and you did not record it, declare `order =
          "lost"`: scoring the stored column order then counts runs no respondent
          saw.
        Layout: not reported -- item metadata declares no usable `scale` column.
        Missing responses: none.
      

