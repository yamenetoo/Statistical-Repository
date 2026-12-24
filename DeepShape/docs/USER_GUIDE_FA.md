# DeepShape — راهنمای جامع کاربر و روش‌شناسی پژوهش

> **به‌روزرسانی 0.3.0:** [تغییرات و API جدید](RELEASE_030_FA.md). غربالگری قوی‌تر، کران محافظه‌کارانه FNI، اولویت‌بندی عصبی اختیاری در بانک کامل و گزارش و رابط چندزبانه اضافه شد. محدودیت‌های علمی در یادداشت نسخه آمده‌اند.

[English](USER_GUIDE.md) · [العربية](USER_GUIDE_AR.md) · [فارسی](USER_GUIDE_FA.md) · [صفحه اصلی فارسی](../README_FA.md)

**دامنه:** نسخه 0.3.0 برای خانواده‌های توزیع پیوسته تک‌متغیره. این راهنما پیاده‌سازی فعلی را توضیح می‌دهد و به معنای تکمیل همه مراحل برنامه پژوهشی نیست.

## ۱. شروع کار

Python 3.10 یا جدیدتر را نصب و شاخه پژوهشی را مطابق README دریافت کنید. دستورها را در پوشه DeepShape اجرا کنید. در ویندوز، اگر فعال‌سازی محیط مجازی ممکن نیست، از مسیر کامل مفسر آن استفاده کنید و سیاست اجرای کل سیستم را تغییر ندهید. نصب pip install . برای هسته ریاضی کافی است؛ اطلس و PDF به افزونه‌های ui و report نیاز دارند. افزونه ml تنها هنگام استفاده از --neural ضروری است.

```bash
python -m deepshape --help
python -m deepshape assess --help
python -m deepshape.research --help
python -m deepshape.research run --out results_pilot --reps 100 --seed 42
python -m deepshape assess zubair_exp --refs cegp_exp gamma weibull --metric full --n 5 --out results/full.json
python -m deepshape validate gamma 2
python -m deepshape application
```


## ۲. معماری و جریان کار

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

| ماژول | نقش |
|---|---|
| catalogue.py / expanded.py | تعریف خانواده، دامنه پارامتر و منبع |
| geometry.py / assessment.py | غربالگری عددی، نمایش چندکی، فاصله CDF و جست‌وجو |
| symbolic.py / identifiability.py | نگاشت نمادین و رتبه محلی |
| neural.py / atlas.py | خودرمزگذار اختیاری و اطلس |
| discovery.py | پیمایش CRAN، Crossref و قطعه‌های فرمول |
| certify.py / inference.py | کران‌های مشروط، آزمون DKW و حجم نمونه کافی |
| experiments.py / application.py | شبیه‌سازی، برازش طول عمر و اعتبارسنجی پیش‌بینی |
| reporting.py / research.py | گزارش و خط لوله بازتولیدپذیر |
| app.py | رابط Streamlit |

Engine مدل عصبی اختیاری برای اولویت‌بندی مرجع‌ها می‌پذیرد؛ پیش‌فرض جست‌وجوی کامل و بهینه‌سازی محلی اختیاری است. shortlist_only=True تقریب است.

## ۳. ارزیابی یک خانواده شناخته‌شده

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


رابطه Zubair-G و CEGP در توان مولد برابر 2 توسط [Tahir و Cordeiro](https://doi.org/10.1007/s40745-019-00204-9) مستند شده است. شمول دقیق به هویت ریاضی، یکسان بودن توزیع پایه، تکیه‌گاه و دامنه پارامتر وابسته است؛ فاصله عددی کوچک به تنهایی اثبات نیست. معیار full را جداگانه برای مقایسه در واحدهای اصلی اجرا کنید.

## ۴. تعریف توزیع پیشنهادی پژوهشگر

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


Family به نام یکتا، تاپل مرتب نام پارامترها، کران‌های متناهی صعودی و تابع factory معتبر نیاز دارد که شیئی با متدهای برداری pdf، cdf و ppf برگرداند. شبیه‌سازی به rvs سازگار نیز نیاز دارد. منبع، گروه، تکیه‌گاه و محدودیت پارامترها را مشخص کنید. خانواده بدون پارامتر از تاپل‌های خالی استفاده می‌کند. پارامترهای شکل، مکان و مقیاس SciPy باید صریحاً تعیین شوند؛ مکان یا مقیاس ثابت نماینده کل خانواده مکان‌ـ‌مقیاس نیست. کد ناشناس استخراج‌شده از مقاله‌ها را اجرا نکنید.

## ۵. تفسیر ریاضی فاصله‌ها و شاخص‌ها

$$q_F(u)=\frac{1}{\pi}\arctan\left(\frac{Q_F(u)-Q_F(0.5)}{Q_F(0.75)-Q_F(0.25)}\right),\quad u_i=(i+0.5)/K,\ i=0,\ldots,K-1.$$

$$d_{\mathrm{shape},K}(F,G)=\sqrt{\frac{1}{K}\sum_{i=0}^{K-1}(q_F(u_i)-q_G(u_i))^2}.$$

$$LNI(\theta)=\inf_{G\in\mathcal U_C}d(F_\theta,G),\quad FNI=\sup_{\theta\in\Theta}LNI(\theta).$$

$$\widehat{ANI}=\frac1m\sum_{j=1}^m\widehat{LNI}_j,\quad
\widehat{NCI}_\delta=\frac1m\sum_{j=1}^m\mathbf1\{\widehat{LNI}_j>\delta\},\quad
\widehat{RI}_\delta=1-\widehat{NCI}_\delta.$$


نمایش مقاوم مستلزم دامنه میان‌چارکی مثبت و متناهی و مقادیر چندک متناهی در شبکه است. اثر مکان و مقیاس مثبت را حذف می‌کند و به واریانس متناهی نیاز ندارد، اما تبدیل آرکتانژانت اختلاف دنباله‌ها را فشرده می‌کند. معیار full اختلاف CDF را در اجتماع متناهی نقاط چندکی و در واحدهای اصلی محاسبه می‌کند؛ بنابراین تقریب شبکه‌ای فاصله کولموگروف است، نه مقدار دقیق سوپریمم.

FNI_estimate بیشترین LNI تقریبی مشاهده‌شده در طرح است، نه سوپریمم سراسری و نه لزوماً کران پایین یا بالا؛ خطای نمونه‌گیری پارامتر نامزد و کمینه‌سازی مرجع ممکن است در جهت‌های مخالف عمل کنند. ANI، NCI و RI خلاصه‌های هم‌وزن طرح هستند و بدون انتقال سازگار اندازه طرح تحت بازپارامتردهی ناوردا نیستند.

گزارش کران‌های پارامتر، بذر، تعداد چندک، آستانه، رتبه‌بندی هر نقطه، میانه، صدک نودم و منحنی پوشش را ذخیره می‌کند. برای طرح سفارشی مستند از theta_samples در Engine.assess استفاده کنید. k، bank_size و n را جداگانه تغییر دهید و حساسیت نسبت به دامنه و بذر را بررسی کنید. همگرایی بهینه‌ساز محلی اثبات بهینه سراسری نیست.

PRI_local یک منهای نسبت رتبه عددی به تعداد پارامترهاست. مشتق‌های CDF با تفاضل متناهی و مقیاس‌بندی ستون‌ها با عرض دامنه پارامتر محاسبه می‌شوند. کمبود رتبه محلی به تنهایی عدم شناسایی‌پذیری ساختاری را ثابت نمی‌کند؛ رتبه کامل نیز یک‌به‌یک بودن سراسری را تضمین نمی‌کند. برای خانواده بدون پارامتر، PRI تعریف نشده است.

## ۶. بررسی نمادین

```python
import sympy as s
from deepshape import discover_mapping, verify_identity

x, a, b, rate = s.symbols("x alpha beta rate", positive=True)
F = 1 - s.exp(-a*b*x)
G = 1 - s.exp(-rate*x)
print(discover_mapping(F, G, x, [a,b], [rate]))
print(verify_identity(F, G, {rate: a*b}))
```


SymPy هویت عبارت‌ها را تحت فرض‌های نمادین بررسی می‌کند. جست‌وجو به الگوهای جبری محدود است و همه نگاشت‌های ممکن را بررسی نمی‌کند. اعتبار تکیه‌گاه، محدودیت پارامترها و شمول در هر دو جهت باید جداگانه اثبات شوند. در مثال، انتخاب alpha=rate و beta=1 شمول معکوس را در دامنه مثبت نامحدود ثابت می‌کند؛ دامنه‌های متناهی نرم‌افزار ممکن است محدودیت بیشتری داشته باشند. نتیجه حل‌نشده گواه نوآوری نیست.

## ۷. کران خطا و استنباط آماری

```python
from deepshape import global_min_bounds, dkw_test, sufficient_n

# |t-0.3| is 1-Lipschitz on [0,1] in exact arithmetic.
print(global_min_bounds(lambda t: abs(t[0]-.3),
                        [(0.,1.)], lipschitz=1., tol=1e-4))
# No certified lower bound supplied: reject is None.
print(dkw_test(n=500, delta=.05, alpha=.05))
print(sufficient_n(gap=.05, alpha=.05, beta=.2))
```


روش شاخه و کران به ثابت لیپشیتس اثبات‌شده در نرم اقلیدسی و کران یکنواخت معتبر برای خطای ارزیابی روی جعبه فشرده نیاز دارد. خطای ممیز شناور خودبه‌خود محصور نمی‌شود. ks_bounds با فرض ارزیابی دقیق CDF پیوسته کران‌های یکنوایی می‌دهد. کران بالای FNI در novelty_bounds مستلزم خطای پوشش اثبات‌شده برای فضای نامزد است. خروجی عادی Engine گواه سراسری ندارد.

$$T_n=\inf_{G\in\mathcal U_C}\sup_x|\widehat F_n(x)-G(x)|,\qquad
c_{\alpha,n}=\delta+\sqrt{\frac{\log(2/\alpha)}{2n}}.$$

$$n>\frac{(\sqrt{\log(2/\alpha)}+\sqrt{\log(2/\beta)})^2}{2\Delta^2}.$$


برای مشاهدات کامل مستقل و هم‌توزیع و مجموعه مرجع ثابت، تنها زمانی رد کنید که کران پایین معتبر ریاضی T_n از آستانه بیشتر باشد. Delta فاصله جمعیتی بالاتر از آستانه نوآوری است؛ رابطه حجم نمونه یک شرط کافی محافظه‌کارانه است، نه حداقل دقیق. سانسور، وابستگی و بهینه‌سازی تضمین‌نشده نیازمند بررسی جداگانه‌اند. آزمون بانک متناهی خودبه‌خود به خانواده‌های پارامتری پیوسته تعمیم نمی‌یابد.

## ۸. یادگیری عمیق و اطلس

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


معماری رمزگذار فعلی K سپس 128 و 64 و بعد نهفته (پیش‌فرض 16) است. رمزگشا از 64 و 128 واحد و افزایش‌های مثبت برای بازسازی یکنوا و کراندار استفاده می‌کند. زیان شامل بازسازی، حفظ فاصله، رتبه‌بندی، ناوردایی نسبت به اغتشاش عددی یکنوا و وزن‌دهی دنباله‌هاست. وزن‌های پیش‌فرض (1، 4، 1، 0.5، 0.5) هستند. اغتشاش مصنوعی تضمین ناوردایی نسبت به نمونه‌گیری واقعی نیست.

ارزیابی خانواده‌های کنارگذاشته‌شده، بازیابی نزدیک‌ترین خانواده در مقایسه با بانک چندکی متناهی و RMSE فاصله‌ها را اندازه می‌گیرد. پیش از انتشار، نشت اطلاعات میان مولدهای مرتبط را بررسی و با PCA و جست‌وجوی مستقیم در دقت و هزینه مشابه مقایسه کنید. اطلس سه‌بعدی برای نمایش است، نه اثبات هم‌ارزی یا حفظ فاصله.

## ۹. پیمایش CRAN و مرور ادبیات

```bash
python -m deepshape.research catalogue --out catalogue.json
python -m deepshape.research cran --out cran_trial --limit 10
python -m deepshape.research cran --out cran_full --archives --workers 3
python -m deepshape.research literature "probability distribution family" --until 2026-12-23 --rows 100 --out literature.json
python -m deepshape.research extract article.txt --out formulas.json
Rscript tools/verify_cran.R stats norm mean=0 sd=1
```


با پیمایش محدود شروع کنید. گزینه آرشیو نسخه‌های تاریخی بسته‌های فهرست‌شده را بررسی می‌کند، نه لزوماً همه بسته‌های تاریخی. نام‌های جایگزین و گروه‌های d/p/q/r کشف‌شده صرفاً نامزد هستند. پیمایشگر کد دانلودشده R را اجرا نمی‌کند. ابزار R به بسته نصب‌شده و بررسی‌شده و پارامترهای معتبر نیاز دارد و در محیط توسعه اولیه آزموده نشده است. دستور literature فراداده Crossref را دریافت می‌کند؛ extract متن محلی UTF-8 یا LaTeX را می‌خواند و قطعه فرمول، نه فرمول اعتبارسنجی‌شده، برمی‌گرداند. PDF را جداگانه به متن تبدیل کنید. تاریخ انتشار، DOI، فرمول، فرض‌ها، منبع و موارد غیرقابل‌دسترسی را ثبت کنید و مجوزها را رعایت کنید.

## ۱۰. مونت‌کارلو و کاربرد واقعی

```python
from deepshape import monte_carlo, predictive_cv
mc = monte_carlo(sizes=(30,100,500,2000), repetitions=100,
                 delta=.05, alpha=.05, seed=42)
print(mc["rows"])
print(predictive_cv(folds=4, seed=42))
```


مونت‌کارلوی پیش‌فرض شامل چهار سناریو، چهار اندازه نمونه و بانک ثابت سه توزیع مرجع است. هر سطر نرخ رد و فاصله اطمینان 95 درصد ویلسون را گزارش می‌کند. نرخ رد پایین تحت فرض صفر می‌تواند ناشی از محافظه‌کاری باشد. نتایج بانک متناهی اعتبار استنباط برای تمام فضای پارامتر خانواده‌ها را اثبات نمی‌کند.

کاربرد واقعی از 12 زمان خرابی مرتب‌شده سامانه تهویه هواپیما در boot::aircondit استفاده می‌کند. مدل‌های با تکیه‌گاه مثبت و مکان ثابت صفر برازش می‌شوند. اعتبارسنجی از بخش‌بندی مشترک، میانگین منفی لگاریتم چگالی خارج از نمونه و توزیع نمایی از پیش تعیین‌شده به عنوان مبنا استفاده می‌کند. سودمندی مثبت یعنی زیان پیش‌بینی کمتر از مبنا، نه نوآوری ریاضی. مرتب بودن داده‌ها ترتیب زمانی یا استقلال را ثابت نمی‌کند؛ نتایج توصیفی هستند.

## ۱۱. بازتولید اجرای آزمایشی و خروجی‌ها

```bash
python -m pip install ".[ml,ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_v030 --reps 100 --epochs 20 --seed 42 --neural
python -m streamlit run app.py
```


| فایل | محتوا |
|---|---|
| manifest.json | نسخه، بذر، تعداد رکورد و دامنه |
| catalogue.json | فهرست توسعه‌یافته غربال‌شده |
| assessment/report.json | برآوردهای نقطه‌ای و هشدارها |
| assessment/report.pdf و report.tex | جدول خلاصه و محدودیت‌ها |
| monte_carlo.json | نرخ رد، تکرارها و فاصله اطمینان |
| predictive.json | زیان توصیفی خارج از نمونه |
| symbolic_discovery.json | نگاشت پارامتری پیشنهادی |
| certificate_demo.json | نمونه کران مشروط |
| atlas.html | اطلس تعاملی مستقل Plotly |
| neural.json و encoder.pt | تاریخچه، ارزیابی و وزن‌های اختیاری مدل |

خط لوله پژوهش مجموعه کوچک انتخاب‌شده‌ای از مرجع‌ها را ارزیابی می‌کند، نه همه رکوردهای فهرست توسعه‌یافته. افزایش تعداد تکرار یا دوره آموزش به تنهایی مطالعه آماده انتشار ایجاد نمی‌کند. برای هر اجرا پوشه خروجی تازه انتخاب کنید. برچسب‌ها و گزارش‌ها به سه زبان موجودند؛ PDF فارسی/عربی به XeLaTeX و قلم نصب‌شده مناسب نیاز دارد. کلیدهای JSON انگلیسی می‌مانند.

## ۱۲. رفع اشکال و آمادگی انتشار

| مشکل | راهکار |
|---|---|
| Python یا ماژول یافت نمی‌شود | python --version را بررسی و با همان مفسر نصب کنید |
| حجم نصب PyTorch زیاد است | ml و --neural را حذف کنید |
| Plotly یا ReportLab نصب نیست | افزونه‌های ui و report را نصب کنید |
| پارامتر خارج از دامنه | تعریف خانواده و کران‌ها را بررسی کنید |
| چندک یا IQR نامعتبر | تکیه‌گاه، PPF و پایداری عددی را بررسی کنید |
| FNI نزدیک صفر | هویت نمادین و شمول دوطرفه را بررسی کنید |
| جست‌وجوی نمادین حل‌نشده | فرض‌ها را بازبینی و تحلیل ریاضی را تکمیل کنید |
| خطای CRAN | گزارش خطا را بررسی و با حفظ فایل‌های ذخیره‌شده دوباره تلاش کنید |
| مشکل دکمه خروجی | از export_report یا CLI پژوهش استفاده کنید؛ رابط زنده مستقلاً تأیید نشده است |

پیش از ارسال مقاله: نسخه کد و وابستگی‌ها را ثابت کنید، تنظیمات و بذر را نگه دارید، مجموعه مرجع تاریخی را مستند کنید، خانواده‌ها را بر اساس مولد تفکیک کنید، روش عصبی و عددی را مقایسه کنید، خطا و عدم قطعیت را گزارش دهید، فرض‌های قضایا را بررسی کنید و موارد شکست و خروجی‌های بازتولیدپذیر را حفظ کنید. از نمونه اولیه برای ادعای نوآوری مطلق استفاده نکنید.
