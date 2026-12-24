# StressSystems — الدليل العربي

[English](README.md) · [العربية](README_AR.md) · [فارسی](README_FA.md)

![version](https://img.shields.io/badge/version-0.1.1-blue) ![license](https://img.shields.io/badge/license-GPL--3-green)

**حزمة R لحساب وتقدير موثوقية نماذج الإجهاد–المتانة لتوزيعات احتمالية مستمرة متوافقة ومستقلة، للمكونات المفردة والأنظمة متعددة المكونات.**

هذا دليل عربي للبدء والاستخدام؛ تتوفر التفاصيل الكاملة والمعايير الرياضية لجميع المقدّرات في [الدليل الإنجليزي](README.md).

## نظرة عامة

يمثل X المتانة العشوائية وY الإجهاد العشوائي. يعمل المكوّن عندما تتجاوز المتانة الإجهاد. تتيح الحزمة تعريف التوزيعات بالاسم أو باستخدام دالتي الكثافة والتوزيع التراكمي، وتدعم خمسة توابع للموثوقية وسبعة تكوينات للنماذج، إضافة إلى تقدير المعلمات وفترات الثقة والمحاكاة.

![مخطط تصنيف نماذج الإجهاد والمتانة](docs/stress-strength-model-tree.svg)

**الشكل 1.** تصنيف النماذج الإحصائية المدعومة.

## التثبيت

```r
# install.packages("remotes")
remotes::install_github("yamenetoo/Statistical-Repository",
                        ref = "cran/stresssystems-0.1.1", subdir = "StressSystems")
library(StressSystems)
```

تعتمد الحزمة على stats وutils وparallel؛ وتستخدم testthat للاختبارات وknitr وrmarkdown لبناء الدليل التطبيقي.

## بداية سريعة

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

## التوزيعات

| الاسم | المعلمات | المجال |
|---|---|---|
| toppleone | shape | (0,1) |
| genrayleigh | shape, rate | موجب |
| weibull, gamma, norm | بحسب التوزيع | بحسب التوزيع |

تستخدم `genrayleigh` معلمة المعدل لا المقياس. يمكن استعمال أي عائلة متوافقة تتوفر لها دالتا الكثافة والتوزيع التراكمي، أو تعريفها عبر `ss_dist(d = ..., p = ...)` مع تحديد المجال والقيود. يمكن توفير دالتي الكميات والتوليد العشوائي اختيارياً؛ وإلا يجري الحصول عليهما بالعكس العددي. القيود المدعومة تشمل positive وunit وreal والمجالات المحدودة. يفضل تحديد حدود الدعم صراحة للتوزيعات المحدودة.

```r
W <- ss_dist("weibull", par = c(shape = 2, scale = 1.5))
G <- ss_dist("gamma")
N <- ss_dist("norm")
```

## نماذج الموثوقية

### المكون المفرد — ss_R()

```math
R(c)=\Pr(cY\lt X)=\int F_Y(x/c)f_X(x)\,dx,\quad c>0.
```

عند c = 1 نحصل على النموذج الكلاسيكي، وعند تغيير c نحصل على نموذج الإجهاد المضاعف أو المخفف.

### الإجهادات المتعددة — ss_multistress()

في الوضع shared يواجه مكوّن واحد جميع الإجهادات المستقلة:

```math
R_{\mathrm{shared}}=E_X\!\left[\prod_{j=1}^{k}F_{Y_j}(X/c)\right].
```

وفي الوضع independent يوجد مكوّن مستقل لكل إجهاد:

```math
R_{\mathrm{independent}}=\prod_{j=1}^{k}\Pr(cY_j\lt X_j).
```

### نموذج المتغيرات الثلاثة — ss_R3()

احتمال الترتيب Z ثم Y ثم X؛ لا يجوز ضرب الاحتمالين الهامشيين لأنهما يشتركان في Y.

```math
R_3=E_Y\!\left[F_Z(Y)\{1-F_X(Y)\}\right].
```

### نظام s من k — ss_sk()

ينجح النظام إذا صمد ما لا يقل عن s من المكونات أمام الإجهاد المشترك. تفترض الصيغة استقلال المتانات المتماثلة توزيعياً واستقلالها عن الإجهاد.

```math
R_{s,k}=\sum_{i=s}^{k}\binom{k}{i}E_Y\!\left[\{1-F_X(cY)\}^{i}F_X(cY)^{k-i}\right].
```

### النظام المتتابع — ss_cascade()

عند فشل مرحلة تتولى المرحلة التالية العمل مع تغيير الإجهاد. تفترض الصيغة استقلال المراحل، وحاصل الضرب الفارغ يساوي واحداً.

```math
P_i=\Pr(c^{i-1}Y_i\lt X_i),\qquad R=\sum_{i=1}^{n}P_i\prod_{j=1}^{i-1}(1-P_j).
```

### أمثلة النماذج

```r
ss_R(X, Y, par_x = px, par_y = py, c = 1.5)
ss_multistress(X, Y, par_x = px,
               par_y = data.frame(shape = c(1, 2), rate = c(2, 3)))
ss_R3(lower = X, stress = Y, upper = X,
      par_z = c(shape = 0.3), par_y = py, par_x = c(shape = 0.9))
ss_sk(X, Y, s = 2, k = 3, par_x = px, par_y = py)
ss_cascade(X, Y, n = 3, c = 0.8, par_x = px, par_y = py)
```

## تقدير المعلمات والاستدلال

| الطريقة | الوظيفة |
|---|---|
| mle | الإمكان الأعظم |
| mps | حاصل ضرب الفواصل الأعظم |
| lse / wlse | المربعات الصغرى / الموزونة |
| cvm / ad | مسافة كرامر–فون ميزس / أندرسون–دارلينغ |
| jackknife / bootstrap | تصحيح التحيز بإعادة المعاينة |
| bayes | تقدير بايزي بطريقة Metropolis–Hastings |

تتيح `ss_estimate_R()` تقدير R وفترات دلتا (مع MLE) أو bootstrap المعلمية أو الفترات البعدية مع التقدير البايزي. ويختار الوضع auto الفترات بحسب طريقة التقدير المدعومة.

```r
ss_fit(y, Y, method = "mps")
ss_fit(x, X, method = "jackknife", base = "mle")
ss_fit(x, X, method = "bootstrap", B = 500, type = "parametric")
ss_estimate_R(x, y, X, Y, method = "mps", ci = "boot", B = 500)
ss_estimate_R(x, y, X, Y, method = "bayes", iter = 5000)
```

## محاكاة مونت كارلو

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

يتضمن الملخص القيمة الحقيقية والتقدير المتوسط والتحيز ومتوسط مربع الخطأ والتغطية وطول الفترة وعدد المحاولات الفاشلة. ويمكن توسيع عدد المحاولات وفق الهدف البحثي. يدعم Linux وmacOS التنفيذ المتوازي؛ استخدم cores = 1 للتشغيل المتوافق عبر الأنظمة.

## الدوال الأساسية

| الدالة | الاستخدام |
|---|---|
| ss_dist | تعريف التوزيع |
| ss_R | المكوّن المفرد والإجهاد المضاعف |
| ss_multistress | الإجهادات المتعددة |
| ss_R3 | نموذج المتغيرات الثلاثة |
| ss_sk | نظام s من k |
| ss_cascade | النظام المتتابع |
| ss_fit | تقدير المعلمات |
| ss_jackknife / ss_bootstrap / ss_bayes | تصحيح التحيز والتقدير البايزي |
| ss_estimate_R | تقدير الموثوقية وفتراتها |
| ss_simulate / ss_simulate_grid | دراسات المحاكاة |
| d/p/q/rtoppleone وd/p/q/rgenrayleigh | الكثافة والتوزيع والكميات والتوليد |

## التفاصيل العددية والتوثيق

يعتمد التكامل، عند توفر دالة الكميات، على مقياس الاحتمال؛ وتستخدم طرق التكامل المقطعي أو محاكاة مونت كارلو مع تحذير عند تعذر التكامل. تُنفذ عمليات التحسين ضمن مقياس غير مقيّد بعد تحويل المعلمات.

- [الدليل الإنجليزي الكامل](README.md)
- [مصدر الدليل التطبيقي](vignettes/StressSystems.Rmd)
- [صفحات المساعدة](man/)
- [دفتر الأمثلة](notebooks/StressSystems_examples.ipynb)
- [سجل التغييرات](NEWS.md)

ملفات PDF في docs تعود إلى الإصدار 0.1.0؛ راجع المصدر الحالي للنسخة الأحدث.

## الاختبارات والاستشهاد

يمكن للمطور تشغيل `devtools::test()` و`devtools::check()` من مجلد الحزمة. للاستشهاد استخدم بيانات BibTeX في [القسم الإنجليزي](README.md#citation).

## المؤلفون والترخيص

| Author | ORCID |
|---|---|
| Mohamad Yamen AL Mohamad (maintainer) | [0009-0009-1665-7203](https://orcid.org/0009-0009-1665-7203) |
| Ali Akbar Heydari | [0000-0002-1236-3189](https://orcid.org/0000-0002-1236-3189) |
| Hossein Jabbari Khamnei | [0000-0003-0902-0967](https://orcid.org/0000-0003-0902-0967) |

قسم الإحصاء، جامعة تبريز، إيران. الترخيص GPL (≥ 3).
