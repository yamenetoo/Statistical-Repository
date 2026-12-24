# StressSystems — راهنمای فارسی

[English](README.md) · [العربية](README_AR.md) · [فارسی](README_FA.md)

![version](https://img.shields.io/badge/version-0.1.1-blue) ![license](https://img.shields.io/badge/license-GPL--3-green)

**بستهٔ R برای محاسبه و برآورد قابلیت اطمینان مدل‌های تنش–مقاومت با توزیع‌های پیوستهٔ سازگار و مستقل، برای مؤلفه‌های منفرد و سامانه‌های چندمؤلفه‌ای.**

این راهنمای فارسی برای شروع و استفاده است؛ جزئیات کامل و معیارهای ریاضی برآوردگرها در [راهنمای انگلیسی](README.md) آمده‌اند.

## معرفی

X مقاومت تصادفی و Y تنش تصادفی است. مؤلفه هنگامی کار می‌کند که مقاومت از تنش بیشتر باشد. بسته امکان تعریف توزیع‌ها با نام یا توابع چگالی و توزیع تجمعی را فراهم می‌کند و پنج تابع قابلیت اطمینان، هفت پیکربندی مدل، برآورد پارامترها، فاصله‌های اطمینان و شبیه‌سازی را پوشش می‌دهد.

![درخت طبقه‌بندی مدل‌های تنش و مقاومت](docs/stress-strength-model-tree.svg)

**شکل ۱.** طبقه‌بندی مدل‌های آماری پشتیبانی‌شده.

## نصب

```r
# install.packages("remotes")
remotes::install_github("yamenetoo/Statistical-Repository",
                        ref = "cran/stresssystems-0.1.1", subdir = "StressSystems")
library(StressSystems)
```

وابستگی‌های اصلی stats، utils و parallel هستند. برای آزمون‌ها از testthat و برای ساخت راهنمای کاربردی از knitr و rmarkdown استفاده می‌شود.

## شروع سریع

```r
library(StressSystems)
X <- ss_dist("toppleone")
Y <- ss_dist("genrayleigh")
px <- c(shape = 0.7)
py <- c(shape = 1, rate = 2)
ss_R(X, Y, par_x = px, par_y = py)
set.seed(1)
x <- rtoppleone(30, shape = 0.7)
y <- rgenrayleigh(30, shape = 1, rate = 2)
ss_estimate_R(x, y, X, Y, method = "mle")
```

## توزیع‌ها

| نام | پارامترها | تکیه‌گاه |
|---|---|---|
| toppleone | shape | (0,1) |
| genrayleigh | shape, rate | مثبت |
| weibull, gamma, norm | وابسته به توزیع | وابسته به توزیع |

در genrayleigh پارامتر نرخ به‌کار می‌رود، نه مقیاس. هر خانوادهٔ سازگار که تابع چگالی و توزیع تجمعی داشته باشد قابل استفاده است. توزیع دلخواه را می‌توان با `ss_dist(d = ..., p = ...)` و تعیین تکیه‌گاه و قیود تعریف کرد. توابع چندک و تولید تصادفی اختیاری هستند؛ در نبود آنها از وارون‌سازی عددی استفاده می‌شود. قیود positive، unit، real و بازه‌های محدود پشتیبانی می‌شوند. برای توزیع‌های محدود بهتر است مرزهای تکیه‌گاه صریحاً تعیین شوند.

```r
W <- ss_dist("weibull", par = c(shape = 2, scale = 1.5))
G <- ss_dist("gamma")
N <- ss_dist("norm")
```

## مدل‌های قابلیت اطمینان

### مؤلفهٔ منفرد — ss_R()

```math
R(c)=\Pr(cY\lt X)=\int F_Y(x/c)f_X(x)\,dx,\quad c>0.
```

برای c = 1 مدل کلاسیک و با تغییر c مدل تنش تقویت‌شده یا تضعیف‌شده حاصل می‌شود.

### تنش‌های چندگانه — ss_multistress()

در حالت shared یک مؤلفه باید در برابر تمام تنش‌های مستقل مقاومت کند:

```math
R_{\mathrm{shared}}=E_X\!\left[\prod_{j=1}^{k}F_{Y_j}(X/c)\right].
```

در حالت independent برای هر تنش یک مؤلفهٔ مستقل وجود دارد:

```math
R_{\mathrm{independent}}=\prod_{j=1}^{k}\Pr(cY_j\lt X_j).
```

### مدل سه‌متغیره — ss_R3()

احتمال ترتیب Z، Y و X محاسبه می‌شود؛ ضرب احتمال‌های حاشیه‌ای درست نیست، زیرا دو رویداد در Y مشترک‌اند.

```math
R_3=E_Y\!\left[F_Z(Y)\{1-F_X(Y)\}\right].
```

### سامانهٔ s از k — ss_sk()

سامانه هنگامی موفق است که دست‌کم s مؤلفه در برابر تنش مشترک دوام آورند. فرمول بر استقلال مقاومت‌های هم‌توزیع و استقلال آنها از تنش استوار است.

```math
R_{s,k}=\sum_{i=s}^{k}\binom{k}{i}E_Y\!\left[\{1-F_X(cY)\}^{i}F_X(cY)^{k-i}\right].
```

### سامانهٔ آبشاری — ss_cascade()

پس از خرابی هر مرحله، مرحلهٔ بعدی با تنش مقیاس‌یافته فعال می‌شود. مراحل مستقل فرض می‌شوند و حاصل‌ضرب تهی برابر یک است.

```math
P_i=\Pr(c^{i-1}Y_i\lt X_i),\qquad R=\sum_{i=1}^{n}P_i\prod_{j=1}^{i-1}(1-P_j).
```

### مثال‌های مدل‌ها

```r
ss_R(X, Y, par_x = px, par_y = py, c = 1.5)
ss_multistress(X, Y, par_x = px,
               par_y = data.frame(shape = c(1, 2), rate = c(2, 3)))
ss_R3(lower = X, stress = Y, upper = X,
      par_z = c(shape = 0.3), par_y = py, par_x = c(shape = 0.9))
ss_sk(X, Y, s = 2, k = 3, par_x = px, par_y = py)
ss_cascade(X, Y, n = 3, c = 0.8, par_x = px, par_y = py)
```

## برآورد پارامترها و استنباط

| روش | کاربرد |
|---|---|
| mle | درست‌نمایی بیشینه |
| mps | حاصل‌ضرب بیشینهٔ فاصله‌ها |
| lse / wlse | کمترین مربعات / وزنی |
| cvm / ad | فاصلهٔ کرامر–فون میزس / اندرسون–دارلینگ |
| jackknife / bootstrap | اصلاح اریبی با بازنمونه‌گیری |
| bayes | برآورد بیزی با Metropolis–Hastings |

تابع `ss_estimate_R()` قابلیت اطمینان و فاصلهٔ دلتا (با MLE)، بوت‌استرپ پارامتری یا فاصلهٔ پسین بیزی را ارائه می‌دهد. حالت auto فاصله را بر اساس روش پشتیبانی‌شده انتخاب می‌کند.

```r
ss_fit(y, Y, method = "mps")
ss_fit(x, X, method = "jackknife", base = "mle")
ss_fit(x, X, method = "bootstrap", B = 500, type = "parametric")
ss_estimate_R(x, y, X, Y, method = "mps", ci = "boot", B = 500)
ss_estimate_R(x, y, X, Y, method = "bayes", iter = 5000)
```

## شبیه‌سازی مونت کارلو

```r
sim <- ss_simulate(X, Y, par_x = px, par_y = py,
                   n = c(10, 25, 50), MC = 100,
                   methods = c("mle", "mps"), seed = 2026, cores = 1)
sim$summary
sim$parameters
grid_x <- data.frame(shape = c(0.3, 0.7))
grid_y <- data.frame(shape = c(1, 2), rate = c(2, 3))
res <- ss_simulate_grid(X, Y, grid_x, grid_y, n = c(10, 25),
                        MC = 100, methods = c("mle", "mps"), seed = 2026)
write.csv(res$summary, "R_summary.csv", row.names = FALSE)
```

خلاصه شامل مقدار واقعی، میانگین برآورد، اریبی، میانگین مربعات خطا، پوشش، طول فاصله و تعداد تکرارهای ناموفق است. تعداد تکرارها را می‌توان متناسب با هدف پژوهش افزایش داد. اجرای موازی در Linux و macOS پشتیبانی می‌شود؛ cores = 1 برای اجرای سازگار در سامانه‌های مختلف مناسب است.

## توابع اصلی

| تابع | کاربرد |
|---|---|
| ss_dist | تعریف توزیع |
| ss_R | مؤلفهٔ منفرد و تنش مقیاس‌یافته |
| ss_multistress | تنش‌های چندگانه |
| ss_R3 | مدل سه‌متغیره |
| ss_sk | سامانهٔ s از k |
| ss_cascade | سامانهٔ آبشاری |
| ss_fit | برآورد پارامترها |
| ss_jackknife / ss_bootstrap / ss_bayes | اصلاح اریبی و برآورد بیزی |
| ss_estimate_R | برآورد قابلیت اطمینان و فاصله‌ها |
| ss_simulate / ss_simulate_grid | مطالعات شبیه‌سازی |
| d/p/q/rtoppleone و d/p/q/rgenrayleigh | چگالی، توزیع، چندک و تولید تصادفی |

## جزئیات عددی و مستندات

در صورت وجود تابع چندک، انتگرال‌گیری روی مقیاس احتمال انجام می‌شود. در صورت نیاز از انتگرال‌گیری قطعه‌ای و در صورت شکست انتگرال‌گیری، از مونت کارلو همراه با هشدار استفاده می‌شود. بهینه‌سازی پس از تبدیل پارامترها روی مقیاس بدون قید انجام می‌گیرد.

- [راهنمای کامل انگلیسی](README.md)
- [منبع راهنمای کاربردی](vignettes/StressSystems.Rmd)
- [صفحه‌های راهنما](man/)
- [دفتر مثال‌ها](notebooks/StressSystems_examples.ipynb)
- [تاریخچهٔ تغییرات](NEWS.md)

فایل‌های PDF در docs مربوط به نسخهٔ 0.1.0 هستند؛ برای نسخهٔ جدیدتر به منبع فعلی مراجعه کنید.

## آزمون و استناد

توسعه‌دهندگان می‌توانند `devtools::test()` و `devtools::check()` را در پوشهٔ بسته اجرا کنند. برای استناد از BibTeX در [راهنمای انگلیسی](README.md#citation) استفاده کنید.

## نویسندگان و مجوز

| Author | ORCID |
|---|---|
| Mohamad Yamen AL Mohamad (maintainer) | [0009-0009-1665-7203](https://orcid.org/0009-0009-1665-7203) |
| Ali Akbar Heydari | [0000-0002-1236-3189](https://orcid.org/0000-0002-1236-3189) |
| Hossein Jabbari Khamnei | [0000-0003-0902-0967](https://orcid.org/0000-0003-0902-0967) |

گروه آمار، دانشگاه تبریز، ایران. مجوز GPL (≥ 3).
