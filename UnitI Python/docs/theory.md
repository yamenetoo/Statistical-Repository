# Theory

Let `Y = g(X)` with `g` monotone.

**Increasing g:** \(F_Y(y)=F_X(g^{-1}(y))\), \(Q_Y(p)=g(Q_X(p))\).

**Decreasing g:** \(F_Y(y)=S_X(g^{-1}(y))\), \(Q_Y(p)=g(Q_X(1-p))\).

**Density:** \(f_Y(y)=f_X(g^{-1}(y))\,\left|\dfrac{d g^{-1}}{dy}\right|\), evaluated on the log scale
as `base logpdf + logjac` for stability. Survival functions are used for decreasing maps to keep
accuracy in the tails. Fitting maximises the likelihood of `ginv(data)` plus the Jacobian term.
