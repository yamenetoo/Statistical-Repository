"""Shape distance between two laws: location and scale are ignored."""
import numpy as np
from scipy import stats as st
import shapenovelty as sn

u = (np.arange(1, 400001) - .5) / 400000          # fine grid
print("uniform vs normal      d_S = %.3f" % sn.shape_distance(u, st.norm.ppf(u)))      # 0.214
print("logistic vs normal     d_S = %.3f" % sn.shape_distance(st.logistic.ppf(u), st.norm.ppf(u)))
print("Laplace vs Student t6  d_S = %.3f  (same skewness 0 and kurtosis 6)" % sn.shape_distance(st.laplace.ppf(u), st.t.ppf(u, 6)))
print("N(0,1) vs N(5, 3^2)    d_S = %.3g  (same shape)" % sn.shape_distance(st.norm.ppf(u), 5 + 3 * st.norm.ppf(u)))
