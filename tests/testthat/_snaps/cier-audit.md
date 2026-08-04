# print reads the design in prose

    Code
      print(cier_audit(responses, mixed_items()))
    Output
      -- cier_design -----------------------------------------------------------------
      120 respondents x 44 items.
      Response options: 5 and 9 -- this battery MIXES response formats, which means
        different things to different indices (see the per-index note below).
      Keying: 22 forward, 22 reverse-keyed.
      Item scales: 4, of which 4 carry two or more items.
      Administration order: not recorded. cier reads the COLUMN order as the order
        the items were administered, and cier_longstring, cier_autocorrelation and
        cier_lazr score that sequence. Record it with an integer `order` column on
        `items` if you have it.
      Missing responses: none.
      
      Indices this design supports: 11 of 15.
        cier_gnormed               no -- mixed response-category counts (Gnormed
                                         scores a single Ncat)
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
        cier_attention             no -- needs attention checks (checks = NULL)
      
      Mixed response formats, by index:
        cier_mahalanobis: unaffected -- the score does not change with a per-item
          change of range.
        cier_irv, cier_even_odd, cier_personal_reliability, cier_psychsyn,
          cier_psychant, cier_person_total, cier_ht and cier_autocorrelation: pools
          raw response values across items, so the 9-option items carry more weight
          than the 5-option ones.
        cier_longstring and cier_lazr: reads response codes as symbols from one
          pooled alphabet, so a 5 on a 5-option item and a 5 on a 9-option item are
          the same symbol.
        cier_gnormed: cannot be scored on a mixed battery at all.
        Score each same-format block in its own call to keep every index on the
          format it was validated for.
      
      Cutoff rules (index x selector): 152 cells over 11 indices.
        15 eligible, 15 ruled out, 122 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 120 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score with `cutoff = "none"` and pass the values back as
          `scores`, or read `$design` off a cier_screen().
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the design.
      
      Review budgets at n = 120:
        share = 0.01, 0.025, 0.05 and 0.1 all resolve; the smallest that resolves is
          0.00833 (1 / 120).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      

---

    Code
      print(cier_audit(audit_responses(), audit_items()))
    Output
      -- cier_design -----------------------------------------------------------------
      394 respondents x 44 items.
      Response options: 5 on every item.
      Keying: 28 forward, 16 reverse-keyed.
      Item scales: 5, of which 5 carry two or more items.
      Administration order: not recorded. cier reads the COLUMN order as the order
        the items were administered, and cier_longstring, cier_autocorrelation and
        cier_lazr score that sequence. Record it with an integer `order` column on
        `items` if you have it.
      Missing responses: none.
      
      Indices this design supports: 12 of 15.
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
        cier_attention             no -- needs attention checks (checks = NULL)
      
      Cutoff rules (index x selector): 167 cells over 12 indices.
        19 eligible, 0 ruled out, 148 undecided.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score with `cutoff = "none"` and pass the values back as
          `scores`, or read `$design` off a cier_screen().
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the design.
      
      Review budgets at n = 394:
        share = 0.01, 0.025, 0.05 and 0.1 all resolve; the smallest that resolves is
          0.00254 (1 / 394).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      

# print reads the branches a complete, well-declared design never reaches

    Code
      print(cier_audit(holed, ordered))
    Output
      -- cier_design -----------------------------------------------------------------
      30 respondents x 44 items.
      Response options: 5 on every item.
      Keying: 28 forward, 16 reverse-keyed.
      Item scales: 5, of which 5 carry two or more items.
      Administration order: recorded, and the columns are NOT in it. cier scores the
        column order whatever `order` says, so reorder `responses` (and `items` with
        it) before scoring cier_longstring, cier_autocorrelation and cier_lazr.
      Missing responses: 73 of 1320 cells (5.5%); 0 of 30 respondents complete, worst
        row 44 of 44; 1 respondent answered nothing, 1 item was answered by nobody.
      
      Indices this design supports: 12 of 15.
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
        cier_attention             no -- needs attention checks (checks = NULL)
      
      Cutoff rules (index x selector): 167 cells over 12 indices.
        17 eligible, 15 ruled out, 135 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 30 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score with `cutoff = "none"` and pass the values back as
          `scores`, or read `$design` off a cier_screen().
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the design.
      
      Review budgets at n = 30:
        share = 0.01 and 0.025 cut nothing at this n: 0.01 needs 100 finite scores
          and 0.025 needs 40 finite scores.
        share = 0.05 and 0.1 resolve; the smallest that resolves is 0.0333 (1 / 30).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      

---

    Code
      print(cier_audit(audit_responses(1:30), audit_items()[1:5, ]))
    Output
      -- cier_design -----------------------------------------------------------------
      30 respondents x 44 items.
      Item metadata: unusable (item metadata has 5 rows for 44 items). The indices
        that read it will raise a typed error rather than be skipped.
      Response options: not declared (`items` carries no usable `max`), so whether
        this battery mixes response formats is unknown. Observed spans 3, 4 and 5,
        which is a floor -- an option nobody chose narrows it.
      Administration order: not recorded. cier reads the COLUMN order as the order
        the items were administered, and cier_longstring, cier_autocorrelation and
        cier_lazr score that sequence. Record it with an integer `order` column on
        `items` if you have it.
      Missing responses: none.
      
      Indices this design supports: 8 of 15.
        cier_even_odd              no -- item metadata has 5 rows for 44 items
        cier_personal_reliability  no -- item metadata has 5 rows for 44 items
        cier_gnormed               no -- item metadata has 5 rows for 44 items
        cier_ht                    no -- item metadata has 5 rows for 44 items
        cier_total_time            no -- needs completion times (seconds = NULL)
        cier_page_time             no -- needs page times (page_seconds = NULL)
        cier_attention             no -- needs attention checks (checks = NULL)
        Fix the `items` frame before screening: an index blocked by metadata raises a
          typed error rather than being skipped.
      
      Cutoff rules (index x selector): 110 cells over 8 indices.
        10 eligible, 15 ruled out, 85 undecided.
        cier_mahalanobis: no cell is well defined -- a 44 x 44 covariance estimated
          from 30 respondents is ill-conditioned (R-DIM wants n >= 220), so the
          distances are inflated by sampling error in the inverse rather than by
          anything about the respondent. It is the SCORE that is impugned, not any
          cutoff: cier still scores and still cuts, and this is the number to report
          the caveat against.
        Undecided: two of the four structural rules read the scores, and nothing has
          been scored yet. Score with `cutoff = "none"` and pass the values back as
          `scores`, or read `$design` off a cier_screen().
        Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
          sample attains the level you ask of it, and that sample rides on the
          cier_cutoff() spec rather than on the design.
      
      Review budgets at n = 30:
        share = 0.01 and 0.025 cut nothing at this n: 0.01 needs 100 finite scores
          and 0.025 needs 40 finite scores.
        share = 0.05 and 0.1 resolve; the smallest that resolves is 0.0333 (1 / 30).
        Counted on respondents where the cutoff counts finite scores, so an index
          that abstains for anybody has fewer -- read this as an upper bound.
      

