# the spec and the perturbed truth container print

    Code
      cier_perturb(acquiescent = list(prevalence = 0.05, prob = 0.4), slip = list(
        prevalence = 0.02, rate = 0.1, kind = "reverse"))
    Output
      -- cier_perturb ----------------------------------------------------------------
      * acquiescent: 5.0% of respondents -- shift probability 0.4.
      * slip: 2.0% of respondents -- rate 0.1 per item, kind reverse, burst 1.
      Applied to clean rows, before careless selection. Never counted as careless:
      the masks live in the truth container's $perturb slot.
      
    Code
      cier_contaminate(pt_clean(40L), pt_items(), prevalence = 0.2, seed = 3L,
      perturb = cier_perturb(slip = list(prevalence = 0.1)))$truth
    Output
      -- cier_contaminate truth ------------------------------------------------------
      Careless: 8 of 40 respondents (20.0%), replicate 1.
      Sequence: 10 presented positions, fully recorded.
      Arms (1):
      * random/full/columns: 80 cells applied, 64 changed, mean extent 1.00.
      Clean-row transformations (not careless), respondents carrying each: slip 4 --
      masks in $perturb.
      Cell truth: $applied (the mechanism ran here), $changed (and the value moved).
      Never hand this container to a scoring function -- it holds the clean copy and
      the planting order.
      

