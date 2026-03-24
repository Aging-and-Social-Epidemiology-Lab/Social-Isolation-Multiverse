Social Isolation Multiverse Browser (Decline)
https://aip12.shinyapps.io/decline-dashboard/

This dashboard allows users to explore results from a multiverse analysis evaluating the
impact of a hypothetical intervention that reduces social isolation on rate of decline in cognitive
function. Each point represents a “delta,” defined as the difference in average within-person
rate of cognitive change when comparing the observed (natural course) to a counterfactual scenario
in which social isolation is minimized. The results displayed in this browser are based on
precomputed random samples drawn from the full universe of analytic specifications. Specifically,
100 random samples were generated, each containing 200,000 deltas. These samples were constructed
using random uniform sampling with a deterministic hash-based ordering of the complete set of
multiverse results. 

Tabs:
1 - SE vs PIE:
A plot of delta Standard errors against the deltas.

2- Volcano plot:
A plot of negative-logged (base 10) delta p-values against deltas. 

For reference, each plot contains a heatmap of complete universe results as a static
image in the bottom right corner.

Filters on the left allow one to adjust what score types and score components (and
corresponding frequencies) are included in the plotted deltas. 
The "No. Definitions" text box allows one to plot more or less points. The plotted
points are a random subset of the precomputed random sample's points, and changing
the seed at the bottom will force a draw of a new subset of points. It is advised to
keep the number of plotted points reasonable to avoid crashing the dashboard.  

The "Reset Filters" button will revert the dashboard to original view where all
score components are included.

Summary statistics in the panel at the top update based on current filter selections.
