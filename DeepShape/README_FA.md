# DeepShape Research — مستندات فارسی

> **به‌روزرسانی 0.3.0:** [تغییرات و API جدید](docs/RELEASE_030_FA.md). غربالگری قوی‌تر، کران محافظه‌کارانه FNI، اولویت‌بندی عصبی اختیاری در بانک کامل و گزارش و رابط چندزبانه اضافه شد. محدودیت‌های علمی در یادداشت نسخه آمده‌اند.

[English](README.md) · [العربية](README_AR.md) · [فارسی](README_FA.md)

**چارچوب پژوهشی عصبی‌ـ‌نمادین برای ارزیابی نوآوری، هم‌ارزی و افزونگی پارامتری در خانواده‌های توزیع احتمال پیوسته تک‌متغیره.**

نسخه 0.3.0 | Python 3.10 یا جدیدتر | نمونه اولیه پژوهشی.

[راهنمای جامع کاربر و روش‌شناسی](docs/USER_GUIDE_FA.md) · [English guide](docs/USER_GUIDE.md) · [الدليل العربي](docs/USER_GUIDE_AR.md)

## هدف علمی

بهبود برازش یا افزایش تعداد پارامترها لزوماً به معنای ارائه یک توزیع جدید نیست. DeepShape هم‌ارزی ریاضی، شباهت شکل، اختلاف توزیع کامل، تشخیص‌پذیری آماری و سودمندی پیش‌بینی را از یکدیگر تفکیک می‌کند. نوآوری نسبت به مجموعه مرجع و دامنه‌های پارامتری مشخص ارزیابی می‌شود، نه نسبت به تمام ادبیات علمی جهان.

## امکانات

| بخش | قابلیت |
|---|---|
| فهرست مرجع | 34 رکورد پایه؛ اجرای آزمایشی توسعه‌یافته شامل 339 رکورد، با 53 ورودی اضافی SciPy و 252 ساختار مولد |
| هندسه توزیع | نمایش چندکی مقاوم با میانه و دامنه میان‌چارکی؛ تقریب فاصله CDF |
| شاخص‌های نوآوری | LNI، FNI، ANI، NCI، RI و منحنی پوشش |
| شناسایی‌پذیری | رتبه عددی ژاکوبین و PRI محلی |
| هوش نمادین | جست‌وجوی محدود نگاشت پارامتر و بررسی هویت با SymPy |
| یادگیری عمیق | خودرمزگذار کروی با پنج مؤلفه تابع زیان |
| استنباط | آزمون DKW، کران کافی حجم نمونه و مونت‌کارلو برای بانک ثابت |
| کران‌های عددی | شاخه و کران مشروط به ثابت لیپشیتس معتبر |
| کشف منابع | پیمایش CRAN، فراداده Crossref و استخراج قطعه‌های فرمول از متن |
| کاربرد | داده زمان خرابی سامانه تهویه هواپیما و ارزیابی توصیفی پیش‌بینی |
| خروجی | Streamlit، اطلس سه‌بعدی تعاملی، JSON، PDF و LaTeX |

339 رکورد به معنای 339 خانواده مستقل منتشرشده نیست. بررسی عددی محدود نیز اثبات ریاضی اعتبار در کل فضای پارامتر نیست.

## نصب و اجرا

پیش‌نیاز: Python 3.10 یا جدیدتر، pip و فضای ذخیره‌سازی کافی. PyTorch و R برای هسته ریاضی الزامی نیستند.

```bash
git clone --branch research/deepshape-0.3.0 --single-branch https://github.com/yamenetoo/Statistical-Repository.git
cd Statistical-Repository/DeepShape
```

### ویندوز — PowerShell

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-cache-dir ".[ui,report,test]"
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m deepshape.research run --out results_pilot --reps 100
.\.venv\Scripts\python.exe -m streamlit run app.py
```

در صورت کمبود فضای درایو C، پروژه و محیط مجازی را در درایوی با فضای کافی ایجاد کنید. در دستورهای بعدی، python باید به مفسر محیط مجازی اشاره کند؛ در صورت عدم فعال‌سازی، مسیر کامل آن را جایگزین کنید.

### لینوکس و macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install ".[ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_pilot --reps 100
python -m streamlit run app.py
```

برای نصب فقط هسته، از python -m pip install . استفاده کنید. اجرای کامل خط لوله به افزونه‌های ui و report نیاز دارد.

## مثال نخست: شناسایی یک حالت خاص

```bash
python -m deepshape list
python -m deepshape proofs
python -m deepshape assess zubair_exp --refs cegp_exp gamma weibull --metric shape --n 5 --bank 24 --out results/assessment.json
python -m deepshape rank redundant_exp 1 1
```

رابطه شناخته‌شده Zubair-G و CEGP با توان مولد برابر 2 برای ارزیابی نرم‌افزار به کار می‌رود. فاصله عددی نزدیک صفر به تنهایی اثبات هم‌ارزی نیست. در مثال redundant_exp نرخ مؤثر حاصل‌ضرب دو پارامتر است؛ بنابراین رتبه محلی یک است.

## آموزش اختیاری شبکه عصبی

```bash
python -m pip install ".[ml,ui,report,test]"
python -m deepshape.research run --out results_neural --reps 100 --epochs 20 --seed 42 --neural
```

شبکه برای پیشنهاد نزدیک‌ترین خانواده‌ها طراحی شده است، نه اثبات هم‌ارزی. نتایج آزمایشی اولیه برای ادعای برتری عمومی کافی نیست.

## کشف توزیع‌ها و مرور منابع

```bash
python -m deepshape.research catalogue --out catalogue.json
python -m deepshape.research cran --out cran_trial --limit 10
python -m deepshape.research literature "probability distribution family" --rows 30 --out literature.json
python -m deepshape.research extract article.txt --out formulas.json
```

برای پیمایش گسترده‌تر:

```bash
python -m deepshape.research cran --out cran_full --archives --workers 3
```

ابتدا پیمایش محدود را اجرا کنید. آرشیوها می‌توانند حجم زیادی داشته باشند. تحلیل ایستا کد R دانلودشده را اجرا نمی‌کند. فراداده Crossref و قطعه‌های استخراج‌شده از فرمول‌ها نیازمند بازبینی و اعتبارسنجی هستند. پوشش کامل بسته‌های تاریخی و مقاله‌ها تضمین نمی‌شود.

## تفسیر شاخص‌ها

| شاخص | مفهوم |
|---|---|
| LNI | کمترین فاصله مرجع در یک نقطه پارامتری |
| FNI | بیشترین LNI مشاهده‌شده در طرح عددی |
| ANI | میانگین LNI در طرح |
| NCI | سهم نقاط طرح با فاصله بیشتر از آستانه |
| RI | سهم نقاط با فاصله کمتر یا مساوی آستانه |
| PRI | نسبت کمبود رتبه محلی، نه اثبات عدم شناسایی‌پذیری سراسری |

معیار shape اثر مکان و مقیاس مثبت را حذف می‌کند. معیار full تقریب شبکه‌ای فاصله کولموگروف در واحدهای اصلی است. این دو نتیجه را جداگانه تفسیر کنید.

## فایل‌های خروجی

خط لوله فایل‌های catalogue.json، monte_carlo.json، predictive.json، symbolic_discovery.json، certificate_demo.json، manifest.json، atlas.html و گزارش JSON، PDF و LaTeX در پوشه assessment را ایجاد می‌کند. با --neural فایل‌های neural.json و encoder.pt نیز ساخته می‌شوند. خروجی‌های حجیم در شاخه کد نگهداری نمی‌شوند؛ آن‌ها را با اجرای دستور تولید کنید.

## محدودیت‌های علمی

DeepShape نوآوری مطلق را تضمین نمی‌کند. بهینه‌سازی محلی و طرح پارامتری متناهی گواه بهینه سراسری نیستند. تضمین DKW مستلزم داده‌های کامل مستقل و هم‌توزیع و کران پایین معتبر برای فاصله دقیق تا مجموعه مرجع است. مونت‌کارلوی فعلی از یک بانک متناهی ثابت استفاده می‌کند. پیمایش جامع، بررسی نمادین عمومی و مقایسه گسترده هنوز به پژوهش بیشتر نیاز دارند.

## منابع

- [راهنمای توزیع‌های CRAN](https://cran.r-project.org/web/views/Distributions.html)
- [مستندات SciPy](https://docs.scipy.org/doc/scipy/reference/stats.html)
- [Tahir & Cordeiro — رابطه Zubair-G](https://doi.org/10.1007/s40745-019-00204-9)
- [Wasserstein Wormhole — ICML 2024](https://proceedings.mlr.press/v235/haviv24a.html)

برای بازتولیدپذیری، نسخه کد و وابستگی‌ها، منابع، دامنه‌های پارامتر، بذر تصادفی، تفکیک شبکه، آستانه و تنظیمات بهینه‌سازی را ثبت کنید. برای مثال‌های API و توضیح روش‌ها به [راهنمای جامع فارسی](docs/USER_GUIDE_FA.md) مراجعه کنید.

---
DeepShape Research • v0.3.0 • [Source branch](https://github.com/yamenetoo/Statistical-Repository/tree/research/deepshape-0.3.0/DeepShape)
