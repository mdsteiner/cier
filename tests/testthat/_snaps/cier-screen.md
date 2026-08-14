# print renders the locked cli summary (default battery)

    Code
      print(sc)
    Output
      -- cier_screen -----------------------------------------------------------------
      8 indices on 300 respondents; 6 votes after collapsing shared constructs.
      
      Per-index flags (transparent; not independent votes):
        cier_longstring            0 / 300 (0.0%)  [straightlining]
        cier_irv                   15 / 300 (5.0%)  [straightlining]
        cier_even_odd              45 / 300 (15.0%)  [consistency]
        cier_personal_reliability  15 / 300 (5.0%)  [consistency]
        cier_psychsyn              -- / 0 (cutoff unresolved)  *
        cier_psychant              -- / 0 (cutoff unresolved)  *
        cier_mahalanobis           0 / 300 (0.0%)
        cier_person_total          15 / 300 (5.0%)
      
      Tie mass at the cutoff (the `tie` rule decides these; see ?cier_cutoff):
        cier_even_odd              45 / 300 sit exactly at 1 (flagged)
      
      Notes:
        * cier_psychsyn: no synonym pairs at critical_r = 0.6 (strongest in-tail r = 0.19); see cier_psychsyn_critval()
        * cier_psychant: no antonym pairs at critical_r = 0.6 (strongest in-tail r = -0.198); see cier_psychsyn_critval(antonym = TRUE)
      
      Evidence per respondent:
        Rule: any -- flagged at >= 1 of the votes able to evaluate them.
        Votes able to evaluate: 4 of 6 for every respondent.
        70 flagged, 230 cleared, 0 partial evidence (not evaluable).
      
      Cross-index agreement (observed vs no-alignment baseline; 4 of 6 votes could evaluate anyone):
        flagged by >= 1 vote: 70 / 300 (23.3%); baseline 23.6%
        flagged by >= 2 votes: 5 / 300 (1.7%); baseline 1.7%
        flagged by >= 3 votes: 1 / 300 (0.3%); baseline <0.1%
        flagged by >= 4 votes: 0 / 300 (0.0%); baseline 0.0%
        Attentive samples overlap above this baseline too, so a gap is not by itself
        evidence of careless responding; see ?cier_screen.
      
      Skipped: 0
      

# print reports skipped methods with their reasons

    Code
      print(sc)
    Output
      -- cier_screen -----------------------------------------------------------------
      6 indices on 60 respondents; 5 votes after collapsing shared constructs.
      
      Per-index flags (transparent; not independent votes):
        cier_longstring            0 / 60 (0.0%)  [straightlining]
        cier_irv                   3 / 60 (5.0%)  [straightlining]
        cier_psychsyn              -- / 0 (cutoff unresolved)  *
        cier_psychant              -- / 0 (cutoff unresolved)  *
        cier_mahalanobis           0 / 60 (0.0%)
        cier_person_total          3 / 60 (5.0%)
      
      Notes:
        * cier_psychsyn: no synonym pairs at critical_r = 0.6 (strongest in-tail r = 0.295); see cier_psychsyn_critval()
        * cier_psychant: no antonym pairs at critical_r = 0.6 (strongest in-tail r = -0.467); see cier_psychsyn_critval(antonym = TRUE)
      
      Evidence per respondent:
        Rule: any -- flagged at >= 1 of the votes able to evaluate them.
        Votes able to evaluate: 3 of 5 for every respondent.
        6 flagged, 54 cleared, 0 partial evidence (not evaluable).
      
      Cross-index agreement (observed vs no-alignment baseline; 3 of 5 votes could evaluate anyone):
        flagged by >= 1 vote: 6 / 60 (10.0%); baseline 9.8%
        flagged by >= 2 votes: 0 / 60 (0.0%); baseline 0.3%
        flagged by >= 3 votes: 0 / 60 (0.0%); baseline 0.0%
        Attentive samples overlap above this baseline too, so a gap is not by itself
        evidence of careless responding; see ?cier_screen.
      
      Skipped: 4
        cier_even_odd: needs item metadata (items = NULL)
        cier_personal_reliability: needs item metadata (items = NULL)
        cier_gnormed: needs item metadata (items = NULL)
        cier_ht: needs item metadata (items = NULL)
      

# print tags the opt-in members with their vote groups

    Code
      print(sc)
    Output
      -- cier_screen -----------------------------------------------------------------
      13 indices on 300 respondents; 8 votes after collapsing shared constructs.
      
      Per-index flags (transparent; not independent votes):
        cier_longstring            0 / 300 (0.0%)  [straightlining]
        cier_irv                   15 / 300 (5.0%)  [straightlining]
        cier_even_odd              45 / 300 (15.0%)  [consistency]
        cier_personal_reliability  15 / 300 (5.0%)  [consistency]
        cier_psychsyn              -- / 0 (cutoff unresolved)  *
        cier_psychant              -- / 0 (cutoff unresolved)  *
        cier_mahalanobis           0 / 300 (0.0%)
        cier_person_total          15 / 300 (5.0%)
        cier_autocorrelation       15 / 300 (5.0%)  [straightlining]
        cier_lazr                  15 / 300 (5.0%)  [straightlining]
        cier_total_time            15 / 300 (5.0%)  [timing]
        cier_page_time             46 / 300 (15.3%)  [timing]
        cier_attention             109 / 300 (36.3%)
      
      Tie mass at the cutoff (the `tie` rule decides these; see ?cier_cutoff):
        cier_even_odd              45 / 300 sit exactly at 1 (flagged)
        cier_page_time             46 / 300 sit exactly at 1 (flagged)
        cier_attention             99 / 300 sit exactly at 1 (flagged)
      
      Notes:
        * cier_psychsyn: no synonym pairs at critical_r = 0.6 (strongest in-tail r = 0.19); see cier_psychsyn_critval()
        * cier_psychant: no antonym pairs at critical_r = 0.6 (strongest in-tail r = -0.198); see cier_psychsyn_critval(antonym = TRUE)
      
      Evidence per respondent:
        Rule: any -- flagged at >= 1 of the votes able to evaluate them.
        Votes able to evaluate: 6 of 8 for every respondent.
        196 flagged, 104 cleared, 0 partial evidence (not evaluable).
      
      Cross-index agreement (observed vs no-alignment baseline; 6 of 8 votes could evaluate anyone):
        flagged by >= 1 vote: 196 / 300 (65.3%); baseline 64.7%
        flagged by >= 2 votes: 65 / 300 (21.7%); baseline 21.9%
        flagged by >= 3 votes: 10 / 300 (3.3%); baseline 3.7%
        flagged by >= 4 votes: 1 / 300 (0.3%); baseline 0.3%
        flagged by >= 5 votes: 0 / 300 (0.0%); baseline <0.1%
        flagged by >= 6 votes: 0 / 300 (0.0%); baseline 0.0%
        Attentive samples overlap above this baseline too, so a gap is not by itself
        evidence of careless responding; see ?cier_screen.
      
      Skipped: 0
      

