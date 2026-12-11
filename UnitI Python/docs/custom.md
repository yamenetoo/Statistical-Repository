# Your own transformation

```python
import numpy as np
from unit_transform_dist import Transformation, register_transformation, make_unit_transform

sqexp = Transformation(
    name="sqexp", formula="exp(-x^2)", inverse="sqrt(-log y)", domain="positive", decreasing=True,
    g=lambda x: np.exp(-x**2),
    ginv=lambda y: np.sqrt(-np.log(y)),
    logjac=lambda y: -np.log(2) - np.log(y) - 0.5*np.log(-np.log(y)),   # log |d ginv / dy|
)
register_transformation(sqexp)
make_unit_transform("halfnorm", transform="sqexp").pdf(0.5)
```

`logjac(y)` must return log|dg⁻¹/dy|. Use stable primitives (`log1p`, `expm1`) near 0 and 1.
