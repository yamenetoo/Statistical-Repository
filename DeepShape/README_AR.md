# DeepShape Research — التوثيق العربي

> **تحديث 0.3.0 بعد المراجعة:** [التغييرات والواجهات الجديدة](docs/RELEASE_030_AR.md). أضيف فحص أقوى وحدود FNI آمنة والترتيب العصبي الاختياري للبحث الكامل، وتسميات وتقارير عربية وفارسية. راجع القيود العلمية في ملاحظات الإصدار.

[English](README.md) · [العربية](README_AR.md) · [فارسی](README_FA.md)

**إطار بحثي عصبي رمزي لتقييم الجِدّة والتكافؤ والتكرار المعلمي في عائلات التوزيعات الاحتمالية المستمرة أحادية المتغير.**

الإصدار: 0.3.0 | Python 3.10 فأحدث | نموذج بحثي أولي.

[دليل الاستخدام والمنهجية بالتفصيل](docs/USER_GUIDE_AR.md) · [English guide](docs/USER_GUIDE.md) · [راهنمای فارسی](docs/USER_GUIDE_FA.md)

## الهدف العلمي

لا يعني تحسن AIC أو زيادة عدد المعلمات أن التوزيع جديد. يفصل DeepShape بين التطابق الرياضي، والتشابه الشكلي، والاختلاف بين التوزيعات الكاملة، وقابلية اكتشاف الاختلاف إحصائيًا، والفائدة التنبؤية. جميع نتائج الجِدّة نسبية إلى المكتبة المرجعية ومجالات المعلمات المحددة.

## مكونات الحزمة

| الوحدة | الوظيفة |
|---|---|
| المكتبة المرجعية | 34 سجلًا أساسيًا؛ أنتجت التجربة الموسعة 339 سجلًا، تشمل 252 تركيبًا مولدًا و53 مدخلًا إضافيًا من SciPy |
| المحرك الهندسي | تمثيل الكميات بالوسيط والمدى الربيعي ومقارنة CDF على شبكة |
| مؤشرات الجِدّة | LNI وFNI وANI وNCI وRI ومنحنى التغطية |
| قابلية التحديد | رتبة Jacobian العددية ومؤشر PRI المحلي |
| الذكاء الرمزي | البحث بقوالب تحويل محدودة والتحقق بواسطة SymPy |
| التعلم العميق | شبكة ترميز كروية مع خمس دوال خسارة |
| الاستدلال | DKW وحجم عينة كافٍ ومحاكاة لبنك مرجعي ثابت |
| الضمانات | حدود مشروطة للتحسين العالمي باستخدام Lipschitz |
| المسح المرجعي | CRAN وCrossref واستخراج مقاطع الصيغ من النص |
| التطبيقات | بيانات أعطال تكييف الطائرات وتقييم تنبؤي وصفي |
| التقارير | واجهة Streamlit وأطلس ثلاثي الأبعاد وPDF وLaTeX وJSON |

عدد السجلات لا يساوي عدد العائلات المنشورة المستقلة. والفحص العددي المحدود ليس برهانًا على الصلاحية في كامل فضاء المعلمات.

## التثبيت والتشغيل

تحتاج إلى Python 3.10 أو أحدث ومساحة تخزين مناسبة. لا يلزم تثبيت PyTorch أو R للمحرك الأساسي.

```bash
git clone --branch research/deepshape-0.3.0 --single-branch https://github.com/yamenetoo/Statistical-Repository.git
cd Statistical-Repository/DeepShape
```

### Windows — PowerShell

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-cache-dir ".[ui,report,test]"
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m deepshape.research run --out results_pilot --reps 100
.\.venv\Scripts\python.exe -m streamlit run app.py
```

يمكن وضع المشروع والبيئة الافتراضية على قرص آخر إذا كانت مساحة C: محدودة. الأوامر التالية تستخدم python بعد تفعيل البيئة، أو استبدله بالمسار الكامل إلى مفسر البيئة الافتراضية.

### Linux وmacOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install ".[ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_pilot --reps 100
python -m streamlit run app.py
```

للتثبيت الأساسي فقط استخدم python -m pip install . ؛ تتطلب التقارير والأطلس إضافتي ui وreport.

## مثال أول: اكتشاف توزيع مكرر

```bash
python -m deepshape list
python -m deepshape proofs
python -m deepshape assess zubair_exp --refs cegp_exp gamma weibull --metric shape --n 5 --bank 24 --out results/assessment.json
python -m deepshape rank redundant_exp 1 1
```

العلاقة المعروفة بين Zubair-G وCEGP عند تثبيت أس المولد عند 2 تُستخدم للتحقق من الأداة. المسافة الصغيرة وحدها لا تثبت الهوية. وفي مثال redundant_exp يعتمد التوزيع على حاصل ضرب المعلمتين؛ لذا تكون الرتبة المحلية واحدة.

## تدريب النموذج العصبي اختياريًا

```bash
python -m pip install ".[ml,ui,report,test]"
python -m deepshape.research run --out results_neural --reps 100 --epochs 20 --seed 42 --neural
```

يقترح النموذج أقرب التوزيعات؛ ولا يصدر برهانًا رياضيًا على التكافؤ. نتائج التدريب الأولية ليست دليل تفوق عام.

## المسح المرجعي والأدبيات

```bash
python -m deepshape.research catalogue --out catalogue.json
python -m deepshape.research cran --out cran_trial --limit 10
python -m deepshape.research literature "probability distribution family" --rows 30 --out literature.json
python -m deepshape.research extract article.txt --out formulas.json
```

للمسح الأوسع:

```bash
python -m deepshape.research cran --out cran_full --archives --workers 3
```

ابدأ بالمسح المحدود قبل المسح الكامل. الأرشيفات قد تحتاج إلى مساحة كبيرة. الفحص الساكن لا يشغّل كود R المحمّل. نتائج Crossref ومقاطع الصيغ مرشحات تحتاج إلى التحقق اليدوي. لا يغطي المسح بالضرورة جميع الحزم التاريخية أو جميع المقالات.

## تفسير المؤشرات

| المؤشر | معناه |
|---|---|
| LNI | أقرب مسافة مرجعية عند نقطة معلمات واحدة |
| FNI | أكبر قيمة LNI مشاهدة في التصميم العددي |
| ANI | متوسط LNI في التصميم |
| NCI | نسبة نقاط التصميم التي تتجاوز العتبة |
| RI | نسبة النقاط الواقعة عند العتبة أو تحتها |
| PRI | نسبة نقص الرتبة المحلية، لا إثبات لعدم قابلية التحديد عالميًا |

مقياس shape يزيل الموقع والمقياس الموجب؛ أما full فيقارن CDF في الوحدات الأصلية على شبكة عددية. لا تخلط بين النتيجتين.

## ملفات النتائج

ينشئ أمر البحث ملفات catalogue.json وmonte_carlo.json وpredictive.json وsymbolic_discovery.json وcertificate_demo.json وmanifest.json وatlas.html، ومجلد assessment وفيه التقرير بصيغ JSON وPDF وLaTeX. وعند تشغيل --neural يضاف neural.json وencoder.pt. أعد توليدها محليًا؛ ملفات المخرجات الكبيرة ليست جزءًا من شجرة المصدر.

## القيود العلمية

لا يدّعي DeepShape الجِدّة المطلقة. التحسين المحلي وتصميم المعلمات المحدود لا يضمنان الحل العالمي. يشترط ضمان DKW بيانات مستقلة متطابقة التوزيع كاملة، وحدًا أدنى صالحًا للمسافة الدقيقة إلى المكتبة. المحاكاة الحالية لبنك ثابت محدود. المسح الكامل والتقييم المقارن الموسع والتحقق الرمزي العام لا تزال مهامًا بحثية.

## المراجع

- [دليل CRAN للتوزيعات](https://cran.r-project.org/web/views/Distributions.html)
- [توثيق SciPy](https://docs.scipy.org/doc/scipy/reference/stats.html)
- [Tahir & Cordeiro — علاقة Zubair-G](https://doi.org/10.1007/s40745-019-00204-9)
- [Wasserstein Wormhole — ICML 2024](https://proceedings.mlr.press/v235/haviv24a.html)

سجّل مع كل تجربة إصدار الكود والمكتبات والمصادر ومجالات المعلمات والبذرة ودقة الشبكة والعتبة وإعدادات التحسين. راجع [الدليل العلمي والتطبيقي بالعربية](docs/USER_GUIDE_AR.md) لمزيد من الأمثلة وتفسير النتائج.

---
DeepShape Research • v0.3.0 • [Source branch](https://github.com/yamenetoo/Statistical-Repository/tree/research/deepshape-0.3.0/DeepShape)
