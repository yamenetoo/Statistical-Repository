"""KwLccharts 1.0: independent rank and shape-anchored reference engine."""
from .core import (pdf,logpdf,cdf,ppf,rvs,sf,logsf,hazard,cumhazard,moment,mean,
                   variance,fit_profile,fit_anchored,fit_anchored_batch,fit_anchored_checked)
from .charts import (rank_design,build_chart,calibrate_phase1,evaluate,performance,
                     binomial_ci,alarm,statistic)
__version__="1.0.0"
from .studies import comparison,weibull_comparison,guarantee_row,guarantee_summary,gradual,tax_diagnostics
from .charts import build_from_history,monitor
