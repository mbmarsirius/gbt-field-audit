# Green Bank | Additional checks for version 2

Run in this directory with the dependencies in requirements.txt and Python 3.9. Assertions must be enabled.

    python3 -B check.py
    python3 -B figures.py

The second command regenerates fields.pdf and feasibility.pdf. The first checks counts and classification logic from the derived tables and recalculates the exploratory timing case with local Astropy reference tables. All code runs offline. The four plots from version 1 are retained in the paper.

## Reading the results

* figdata/ra_only_101.csv holds the parent sample. Match medium to id in primary101.csv and dropped.csv. delta_SN is r(S) minus r(N). Figure 4b uses the opposite sign. The predicted positions are based on the truncated Hipparcos H3 and H4 fields for N and on the propagated star for S. H denotes the literal file direction.
* The 31 new profiles in this sample were withheld during preparation of their spectral predictions. The right ascension threshold was chosen after inspection of the metadata. Stars, spectral variants and algorithms do not count as independent telescope observations.
* role_inputs.csv and role_main.csv are the nine additional comparison slots. Match a_id to the original sample, then compare the paired medians in role_cadences.csv. These nine stars are outside the strip. The original threshold does not apply. Both groups occupy even-numbered comparison scans. Exact slot and absolute declination remain unmatched.
* design/strip and design/sequences contain the original plans, model centers and local records of the time the predictions were fixed. These timestamps are local bookkeeping. They have no third-party certification. The plans refer to upstream processing that requires the original archive. The tables here are the post-reduction outputs.
* The remaining tables cover the shuffled 99-row analyses, the short observation (516535), the HIP 116936 comparison, the 102 transitions and the GALFA checks. Results in the 65-scan tally overlap the 101 records. The chain test and timing screen share observations.

For the scientific definitions, observing programs and upstream data sources see Sections 4–7 of the paper. These files reproduce selected results from derived measurements. They do not reconstruct raw voltages, profiles from the full archives or an antenna trajectory.
