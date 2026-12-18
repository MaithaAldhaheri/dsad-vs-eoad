# reports

`results.qmd` is the results report. It reads every number, table, and figure
from `results/`, so nothing in it is typed in by hand.

`pixi run reproduce` builds it at the end of the analysis. `pixi run report`
rebuilds it from existing results. The output is `results.html`.
