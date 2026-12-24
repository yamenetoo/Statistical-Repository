# DeepShape — دليل الاستخدام والمنهجية العلمية

> **تحديث 0.3.0 بعد المراجعة:** [التغييرات والواجهات الجديدة](RELEASE_030_AR.md). أضيف فحص أقوى وحدود FNI آمنة والترتيب العصبي الاختياري للبحث الكامل، وتسميات وتقارير عربية وفارسية. راجع القيود العلمية في ملاحظات الإصدار.

[English](USER_GUIDE.md) · [العربية](USER_GUIDE_AR.md) · [فارسی](USER_GUIDE_FA.md) · [الصفحة الرئيسية العربية](../README_AR.md)

**النطاق:** الإصدار 0.3.0 للتوزيعات المستمرة أحادية المتغير. يشرح هذا الدليل الوظائف الموجودة في الكود، ولا يدّعي اكتمال جميع مراحل المشروع البحثي المقترح.

## 1. البدء بالتشغيل

ثبّت Python 3.10 أو أحدث وانسخ الفرع البحثي حسب README. نفّذ الأوامر من مجلد DeepShape. في Windows، استخدم المسار الكامل لمفسر البيئة الافتراضية إذا تعذر تفعيلها، ولا تغيّر سياسة التنفيذ العامة. التثبيت الأساسي باستخدام pip install . يكفي للمحرك الرياضي؛ ويحتاج الأطلس وPDF إلى ui وreport، أما ml فهو اختياري ما لم تستخدم --neural.

```bash
python -m deepshape --help
python -m deepshape assess --help
python -m deepshape.research --help
python -m deepshape.research run --out results_pilot --reps 100 --seed 42
python -m deepshape assess zubair_exp --refs cegp_exp gamma weibull --metric full --n 5 --out results/full.json
python -m deepshape validate gamma 2
python -m deepshape application
```


## 2. بنية النظام

```mermaid
flowchart TD
    A["Candidate and reference definitions"] --> B["Validity screens and parameter boxes"]
    B --> C["Robust quantile and CDF comparison"]
    C --> D["Optional neural retrieval"]
    C --> E["Direct numerical refinement"]
    D -.-> E
    E --> F["Reference-relative estimates"]
    B --> G["Symbolic identity and domain review"]
    B --> H["Local Jacobian rank"]
    F --> I["Conditional inference and applications"]
    G --> J["Evidence-aware scientific report"]
    H --> J
    I --> J
```

| الملف | الدور |
|---|---|
| catalogue.py / expanded.py | تعريف العائلات ومجالات المعلمات والمصادر |
| geometry.py / assessment.py | الفحص العددي والكميات ومقارنة CDF والبحث |
| symbolic.py / identifiability.py | التحويلات الرمزية والرتبة المحلية |
| neural.py / atlas.py | الترميز العصبي الاختياري والأطلس |
| discovery.py | مسح CRAN وCrossref واستخراج المقاطع |
| certify.py / inference.py | حدود الخطأ المشروطة واختبار DKW وحجم العينة |
| experiments.py / application.py | المحاكاة وملاءمة بيانات الفشل والتحقق التنبؤي |
| reporting.py / research.py | التقارير ومسار إعادة الإنتاج |
| app.py | واجهة Streamlit |

يدعم Engine نموذجًا عصبيًا اختياريًا لترتيب المراجع؛ ويبحث افتراضيًا في جميع العائلات المحددة مع التحسين المحلي اختياريًا. خيار shortlist_only=True تقريبي.

## 3. مثال على تقييم عائلة معروفة

```python
from deepshape import catalogue, Engine, local_rank
from deepshape.reporting import export_report

c = catalogue()
engine = Engine(
    [c["cegp_exp"], c["gamma"], c["weibull"]],
    k=199, bank_size=24, seed=42
)
result = engine.assess(c["zubair_exp"], n=5, delta=0.05, metric="shape")
print(result["FNI_estimate"], result["ANI_estimate"])
print(result["NCI_estimate"], result["RI_estimate"])
print(result["points"][0]["ranking"])
print(local_rank(c["redundant_exp"], [1., 1.]))
export_report(result, "results/assessment")
```


العلاقة بين Zubair-G وCEGP عند تثبيت أس المولد عند 2 موثقة لدى [Tahir وCordeiro](https://doi.org/10.1007/s40745-019-00204-9). إثبات الاحتواء يعتمد على الهوية الرياضية وتوافق الدعم ومجالات المعلمات والتوزيع الأساسي؛ وليس على صغر المسافة العددية فقط. كرّر التحليل بمقياس full لتقييم التوزيعات في وحداتها الأصلية.

## 4. إضافة توزيع خاص بالباحث

```python
from scipy import stats
from deepshape import Family, Engine, catalogue, validate

candidate = Family(
    name="two_parameter_exponential",
    names=("alpha", "beta"),
    bounds=((0.5, 2.0), (0.5, 2.0)),
    factory=lambda alpha, beta: stats.expon(scale=1/(alpha*beta)),
    group="synthetic",
    source="Analytical demonstration"
)
print(validate(candidate.distribution([1., 1.])))
c = catalogue()
engine = Engine([c["exp_rate"]], k=199, bank_size=24, seed=42)
for metric in ("shape", "full"):
    r = engine.assess(candidate, n=8, delta=.05, metric=metric)
    print(metric, r["FNI_estimate"], r["status"])
```


يتطلب Family اسمًا فريدًا، وأسماء معلمات مرتبة، وحدودًا منتهية ومتزايدة، ودالة factory موثوقة تعيد كائنًا يدعم pdf وcdf وppf للمتجهات. وتتطلب المحاكاة rvs متوافقة. حدّد المصدر والتصنيف وافحص الدعم والقيود أولًا. العائلات التي لا تتضمن معلمات تستخدم tuples فارغة. يجب توضيح معلمات الموقع والمقياس؛ فالتوزيع ذو الموقع والمقياس الثابتين لا يمثل العائلة العامة بأكملها. لا تشغّل صيغًا برمجية مجهولة من المقالات.

## 5. تفسير المسافات والمؤشرات

$$q_F(u)=\frac{1}{\pi}\arctan\left(\frac{Q_F(u)-Q_F(0.5)}{Q_F(0.75)-Q_F(0.25)}\right),\quad u_i=(i+0.5)/K,\ i=0,\ldots,K-1.$$

$$d_{\mathrm{shape},K}(F,G)=\sqrt{\frac{1}{K}\sum_{i=0}^{K-1}(q_F(u_i)-q_G(u_i))^2}.$$

$$LNI(\theta)=\inf_{G\in\mathcal U_C}d(F_\theta,G),\quad FNI=\sup_{\theta\in\Theta}LNI(\theta).$$

$$\widehat{ANI}=\frac1m\sum_{j=1}^m\widehat{LNI}_j,\quad
\widehat{NCI}_\delta=\frac1m\sum_{j=1}^m\mathbf1\{\widehat{LNI}_j>\delta\},\quad
\widehat{RI}_\delta=1-\widehat{NCI}_\delta.$$


التمثيل المتين يتطلب مدى ربيعيًا موجبًا ومنتهيًا وكميات منتهية على الشبكة. يزيل تأثير الموقع والمقياس الموجب، ولا يشترط وجود تباين منتهٍ؛ لكنه يضغط اختلافات الذيول. يقارن full دوال CDF على اتحاد محدود من نقاط الكميات، ولذلك فهو تقريب شبكي لمسافة Kolmogorov وليس حسابًا دقيقًا للقيمة العليا.

FNI_estimate هو أكبر LNI تقريبي تمت مشاهدته، وليس supremum عالميًا، ولا يمثل حدًا علويًا أو سفليًا مضمونًا عمومًا؛ فقد تؤثر أخطاء البحث المرجعي وأخذ عينات المعلمات باتجاهين متعاكسين. ANI وNCI وRI ملخصات متساوية الأوزان للتصميم المختار. لا تثبت عند إعادة تحديد المعلمات إلا إذا نُقل مقياس التصميم بصورة متسقة.

يتضمن التقرير الحدود والبذرة ودقة الشبكة والعتبة والترتيب عند كل نقطة والوسيط والمئين التسعين ومنحنى التغطية. يمكن تمرير theta_samples إلى Engine.assess لتصميم خاص موثق. غيّر k وbank_size وn بصورة مستقلة واختبر الحساسية للحدود والبذور. لا يعد نجاح المحسن المحلي برهانًا على الوصول إلى الحل العالمي.

PRI_local يساوي واحدًا ناقص نسبة الرتبة العددية إلى عدد المعلمات. تُحسب مشتقات CDF بفروق منتهية وتُقاس الأعمدة وفق عرض مجالات المعلمات. انخفاض الرتبة المحلي لا يثبت وحده عدم قابلية التحديد البنيوي؛ والرتبة الكاملة لا تضمن الحقن العالمي. المؤشر غير معرّف لعائلة بلا معلمات.

## 6. التحقق الرمزي

```python
import sympy as s
from deepshape import discover_mapping, verify_identity

x, a, b, rate = s.symbols("x alpha beta rate", positive=True)
F = 1 - s.exp(-a*b*x)
G = 1 - s.exp(-rate*x)
print(discover_mapping(F, G, x, [a,b], [rate]))
print(verify_identity(F, G, {rate: a*b}))
```


يتحقق SymPy من الهوية في ظل الافتراضات المعلنة. البحث محدود بقوالب جبرية وليس شاملاً لجميع التحويلات الممكنة. يلزم إثبات توافق الدعم، وصحة تحويل المعلمات، والاحتواء في الاتجاهين بصورة مستقلة. في المثال، يثبت التعويض alpha=rate وbeta=1 الاحتواء العكسي على المجال الموجب غير المحدود؛ أما الصناديق العددية المنتهية فقد تفرض قيودًا إضافية. عدم العثور على تحويل يعني أن المسألة غير محسومة، وليس إثبات الجِدّة.

## 7. حدود الخطأ والاستدلال الإحصائي

```python
from deepshape import global_min_bounds, dkw_test, sufficient_n

# |t-0.3| is 1-Lipschitz on [0,1] in exact arithmetic.
print(global_min_bounds(lambda t: abs(t[0]-.3),
                        [(0.,1.)], lipschitz=1., tol=1e-4))
# No certified lower bound supplied: reject is None.
print(dkw_test(n=500, delta=.05, alpha=.05))
print(sufficient_n(gap=.05, alpha=.05, beta=.2))
```


تتطلب خوارزمية Branch-and-Bound ثابت Lipschitz مثبتًا بالنسبة إلى المسافة الإقليدية، وحدًا منتظمًا مضمونًا لخطأ التقييم على الصندوق المدمج. لا يحتوي الحساب العشري تلقائيًا خطأ التقريب. توفر ks_bounds حدودًا لدوال CDF المستمرة عند الحساب الدقيق، ويتطلب الحد العلوي من novelty_bounds خطأ تغطية مثبتًا لفضاء معلمات المرشح. نتائج Engine العادية ليست شهادات عالمية.

$$T_n=\inf_{G\in\mathcal U_C}\sup_x|\widehat F_n(x)-G(x)|,\qquad
c_{\alpha,n}=\delta+\sqrt{\frac{\log(2/\alpha)}{2n}}.$$

$$n>\frac{(\sqrt{\log(2/\alpha)}+\sqrt{\log(2/\beta)})^2}{2\Delta^2}.$$


تحت افتراض بيانات مستقلة ومتطابقة التوزيع وكاملة ومكتبة ثابتة، نرفض فقط إذا تجاوز حد سفلي صحيح رياضيًا لـ T_n العتبة. تمثل Delta الفارق السكاني فوق عتبة الجِدّة؛ والصيغة لحجم العينة شرط كافٍ محافظ لا الحد الأدنى الدقيق. تحتاج الرقابة والتبعية والتحسين غير المضمون إلى معالجة إضافية. اختبار البنك المحدود لا ينطبق تلقائيًا على العائلات ذات المعلمات المستمرة.

## 8. التعلم العميق والأطلس

```python
from deepshape import catalogue, Engine
from deepshape.neural import train, evaluate
from deepshape.atlas import atlas

c = catalogue()
names = ["gamma", "weibull", "normal", "logistic",
         "lognormal", "student_t", "beta", "kumaraswamy", "burr12"]
engine = Engine([c[n] for n in names], bank_size=32, seed=42)
held = ["beta", "kumaraswamy"]
model, history = train(engine, held, epochs=20, seed=42, device="cpu")
print(evaluate(model, engine, held, k=3))
atlas(engine, model).write_html("atlas.html", include_plotlyjs=True)
```


البنية المنفذة للمشفر K ثم 128 ثم 64 ثم البعد الكامن (16 افتراضيًا). يستخدم المفكك طبقتي 64 و128 وزيادات موجبة لضمان إعادة بناء رتيبة ومحدودة. دالة الخسارة تجمع إعادة البناء والمحافظة على المسافة والترتيب والثبات تجاه اضطرابات عددية رتيبة ومراعاة الذيول؛ بأوزان افتراضية (1، 4، 1، 0.5، 0.5). لا يثبت تدريب الاضطرابات الثبات تجاه تغير العينات الفعلية.

يقيس الاختبار استرجاع أقرب العائلات بالنسبة إلى بنك كميات عددي محدد وخطأ RMSE للمسافات. يجب منع تسرب المعلومات بين المولدات ذات الصلة قبل النشر، والمقارنة مع PCA والبحث المباشر عند دقة وتكلفة متكافئتين. الأطلس ثلاثي الأبعاد للعرض البصري، وليس دليلًا على التكافؤ أو حفظ المسافات.

## 9. مسح CRAN والأدبيات

```bash
python -m deepshape.research catalogue --out catalogue.json
python -m deepshape.research cran --out cran_trial --limit 10
python -m deepshape.research cran --out cran_full --archives --workers 3
python -m deepshape.research literature "probability distribution family" --until 2026-12-23 --rows 100 --out literature.json
python -m deepshape.research extract article.txt --out formulas.json
Rscript tools/verify_cran.R stats norm mean=0 sd=1
```


ابدأ بمسح محدود. خيار الأرشيفات يشمل الإصدارات التاريخية للحزم المفهرسة، ولا يضمن تغطية تاريخية كاملة. الأسماء البديلة والدوال d/p/q/r المكتشفة مرشحات فقط. لا ينفذ الماسح الحزم المحملة. تتطلب أداة R حزمة موثوقة مثبتة ومعلمات صحيحة، ولم تختبر في بيئة التطوير الأصلية. يستخرج Crossref بيانات وصفية، ويقبل extract نصًا محليًا بترميز UTF-8 أو LaTeX؛ ولا يستنتج صيغًا مثبتة تلقائيًا. حوّل PDF إلى نص بأداة منفصلة. سجّل DOI وتاريخ النشر والصيغة الأصلية والقيود والمصادر التي تعذر الوصول إليها، واحترم التراخيص.

## 10. المحاكاة والتطبيقات الحقيقية

```python
from deepshape import monte_carlo, predictive_cv
mc = monte_carlo(sizes=(30,100,500,2000), repetitions=100,
                 delta=.05, alpha=.05, seed=42)
print(mc["rows"])
print(predictive_cv(folds=4, seed=42))
```


تتضمن المحاكاة الافتراضية أربع حالات وأربعة أحجام عينات وبنكًا ثابتًا من ثلاثة توزيعات مرجعية. تحوي النتائج نسبة الرفض وفترة Wilson عند 95%. قد تعكس نسبة الرفض المنخفضة تحت الفرضية الصفرية تحفظ الاختبار. لا تعني نتائج البنك المحدود صلاحية الاستدلال على جميع معلمات العائلات.

تستخدم الدراسة التطبيقية 12 مشاهدة مرتبة لأزمنة أعطال تكييف الطائرات من boot::aircondit في R. تُلائم التوزيعات ذات الدعم الموجب مع تثبيت الموقع عند صفر. يستخدم التحقق التنبؤي الطيات نفسها لكل نموذج، ومتوسط سالب لوغاريتم الكثافة خارج عينة التدريب، والتوزيع الأسي مرجعًا محددًا مسبقًا. الفائدة الموجبة تعني خسارة تنبؤية أقل من المرجع، وليس جِدّة رياضية. البيانات المرتبة لا تثبت الترتيب الزمني أو الاستقلال؛ لذلك تعد النتائج وصفية.

## 11. إعادة إنتاج التجربة وتصدير التقارير

```bash
python -m pip install ".[ml,ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_v030 --reps 100 --epochs 20 --seed 42 --neural
python -m streamlit run app.py
```


| الملف | المضمون |
|---|---|
| manifest.json | الإصدار والبذرة وعدد السجلات والنطاق |
| catalogue.json | المكتبة الموسعة بعد الفحص العددي |
| assessment/report.json | التقديرات عند جميع نقاط التصميم والتنبيهات |
| assessment/report.pdf وreport.tex | ملخص المؤشرات والقيود |
| monte_carlo.json | نسب الرفض والتكرارات وفترات الثقة |
| predictive.json | الخسائر التنبؤية الوصفية |
| symbolic_discovery.json | تحويل المعلمات المرشح |
| certificate_demo.json | مثال على حد الخطأ المشروط |
| atlas.html | أطلس Plotly مستقل |
| neural.json وencoder.pt | سجل التدريب والاختبار ونقطة حفظ النموذج الاختياري |

مسار البحث يقارن عينة مختارة من المكتبة، وليس جميع سجلات الفهرس الموسع. زيادة التكرارات أو الدورات وحدها لا تكفي لدراسة جاهزة للنشر. خصص مجلدًا جديدًا لكل تجربة. تتوفر تسميات وتقارير عربية وفارسية وإنجليزية؛ يتطلب PDF العربي والفارسي XeLaTeX وخطًا مناسبًا مثبتًا. تبقى مفاتيح JSON بالإنجليزية.

## 12. معالجة المشكلات والاستعداد للنشر

| المشكلة | الحل |
|---|---|
| Python أو مكتبة غير موجودة | افحص python --version وثبّت باستخدام مفسر البيئة نفسه |
| PyTorch يستهلك مساحة كبيرة | احذف ml وخيار --neural |
| غياب Plotly أو ReportLab | ثبّت إضافتي ui وreport |
| معلمات خارج الحدود | راجع تعريف العائلة ومجال المعلمات |
| كميات أو IQR غير صالحين | افحص الدعم والدالة العكسية والاستقرار العددي |
| FNI قريب من صفر | افحص الهوية الرمزية والاحتواء في الاتجاهين |
| البحث الرمزي غير محسوم | راجع الافتراضات واستكمل التحليل الرياضي |
| أخطاء CRAN | راجع سجل الأخطاء وأعد المحاولة مع حفظ الأرشيفات |
| مشكلة زر التصدير | استخدم export_report أو research CLI؛ الواجهة الحية غير متحقق منها مستقلًا هنا |

قبل إرسال المقالة: ثبّت إصدار الكود والاعتماديات، وسجّل التصميم والبذور والمكتبة التاريخية، وافصل التدريب والاختبار وفق المولدات، وقارن الطرق العصبية والعددية، وبلّغ عن الأخطاء وعدم اليقين، وتحقق من شروط النظريات، واحتفظ بالحالات الفاشلة والنتائج القابلة لإعادة الإنتاج. لا تستخدم النموذج الأولي لإعلان الأصالة المطلقة.
