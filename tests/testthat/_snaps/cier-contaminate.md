# print renders the contaminated data set and its truth container

    Code
      print(out)
    Output
      -- cier_contaminate ------------------------------------------------------------
      Respondents: 60 x 20 items -- 18 made careless (30.0%), replicate 1.
      Mechanisms: "random" and "midpoint"; extent: "sustained"; layouts: "columns".
      Arms: 2. $arms carries one $responses and $order per arm.
      Truth: $truth -- the clean copy, the cell masks, the realised extents and the
      damage block.
      Simulated carelessness is more stylized than the real thing; anchor accuracy
      claims to labelled data.
      

---

    Code
      print(contamination_truth(out))
    Output
      -- cier_contaminate truth ------------------------------------------------------
      Careless: 18 of 60 respondents (30.0%), replicate 1.
      Sequence: 20 presented positions, fully recorded.
      Arms (2):
      * random/sustained/columns: 176 cells applied, 148 changed, mean extent 0.49.
      * midpoint/sustained/columns: 176 cells applied, 143 changed, mean extent 0.49.
      Cell truth: $applied (the mechanism ran here), $changed (and the value moved).
      Never hand this container to a scoring function -- it holds the clean copy and
      the planting order.
      

---

    Code
      print(single)
    Output
      -- cier_contaminate ------------------------------------------------------------
      Respondents: 60 x 20 items -- 18 made careless (30.0%), replicate 1.
      Mechanisms: "random"; extent: "full"; layouts: "columns".
      Arms: 1. $responses and $order feed cier_prepare() directly.
      Truth: $truth -- the clean copy, the cell masks, the realised extents and the
      damage block.
      Simulated carelessness is more stylized than the real thing; anchor accuracy
      claims to labelled data.
      

