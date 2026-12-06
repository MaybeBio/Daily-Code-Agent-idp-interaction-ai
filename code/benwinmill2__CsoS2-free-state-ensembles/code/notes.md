**The big picture:**
CsoS2 largely, but especially the C-terminal region, is disordered when free but adopts a well defined conformation when bound to shell proteins (CsoS1A hexamers) The repeated [IV]TG motifs act as the points of contact/ hooks for these two proteins. 

**The question:**
How often do predicted free-state ensembles of CsoS2 sample the bound-like conformation of the C-terminal [IV]TG motifs seen in 8B12, and how much does this differ between the methods that generated them?

**Goals:**
compare methods to eachother (bound-likeness) quantify uncertainty and convergence of different computationally derived theoretical free-state conformations. Check whether simulations keep the experimental bound pose stable

**Limitations:**
I have NO experimental data. I will not be able to say which method gives the correct free-state ensemble. Over the course of this project I am gonna be like a scavenger scraping together what other people have already done and seeing if I can draw some interesting conclusions from it for my own personal enrichment. 

**Original motivation:**
I was curious about the CsoS2 conformations but its disordered regions are a poor fit for software like AlphaFold, which predicts only a single structure rather than an ensemble. I came across Head-Gordon lab's work on IDP ensembles, including IDPForge and AlphaFlex. This project arose as a result of wanting to familiarise myself with these resources while also answering my intial questions about CsoS2 using ensembles already available in the Protein Ensemble Database, and hopefully my own simulations if I get that far.

**Acknowledgements:**
Thank you Owen for *almost* onboarding me to your project on the a-carboxysome and thank you CoC advising for having an electronic whiteboard displaying the research interests of the Head-Gordon lab @ Berkeley 



**Verified Info:**
- Gly797 is the G of the I795-T796-G797 motif.
- Biopython 1.88 reads author numbering for 8B12 (712-869); label numbering starts at 706.
- Chain X has five real [IV]TG motifs, all ITG: 713, 724, 795, 806, 848.
- With the 60 assembly operators applied, all five show Thr OG1 near His79 ND1 and Thr N near Ala78 O (2.1-2.9 A). Only 724 and 806 have their partner in the deposited asymmetric unit.
- Motif 713's OG1-ND1 distance (2.09 A) is strangely short
- Entries covering 260-603 cannot contain any of the five motifs (earliest is 713), assuming PED numbering matches 8B12.
- PED25955 (IDPForge, 604-839): residue index + 603 = 8B12 residue number (checked by sequence). Covers motifs 713, 724, 795, 806 (not 848). Bound-like fraction is not enriched at motif positions relative to arbitrary same-length windows (medians 2.5-3.2 A vs 2.8-3.2 A).
- bAIes and HyRes are coarse grained models so I'm looking at the shared atoms to allow for analysis of them
