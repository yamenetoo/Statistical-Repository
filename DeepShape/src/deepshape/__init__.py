from .catalogue import Family,catalogue,CEGP
from .assessment import Engine
from .geometry import shape,grid,validate
from .identifiability import local_rank
from .symbolic import verify_identity,benchmark_proofs
from .inference import dkw_test,sufficient_n
__version__='0.3.0'
from .expanded import expanded_catalogue
from .symbolic import discover_mapping
from .certify import global_min_bounds,ks_bounds,novelty_bounds
from .experiments import monte_carlo,predictive_cv

from .experiments import composite_exponential_test, bootstrap_design
from .symbolic import nested_power_identity
from .identifiability import rank_profile
