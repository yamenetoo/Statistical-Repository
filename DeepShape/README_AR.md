# DeepShape 0.2.0 — دليل عربي

حزمة بحثية لقياس الجِدّة النسبية والتكافؤ والتكرار في عائلات التوزيعات. الإصدار يضم 339 سجلًا مرجعيًا وتجريبيًا بعد الفحص العددي المحدود (ليست 339 عائلة منشورة مستقلة). التحقق الرمزي مقيد بقوالب التحويل، والضمان العالمي مشروط بثابت Lipschitz وحد خطأ مثبتين. لا تُعلن الحزمة الأصالة المطلقة.

## تشغيل Windows

افتح PowerShell في مجلد المشروع:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-cache-dir ".[ml,ui,report,test]"
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m deepshape.research run --out results_v020 --reps 500 --epochs 20 --neural
.\.venv\Scripts\python.exe -m streamlit run app.py
```

يمكن حذف `[ml]` وخيار `--neural` لتجنب تنزيل PyTorch. ضع مجلد المشروع والبيئة الافتراضية على القرص ذي المساحة الكافية.

## مسح المستودعات والأدبيات

```powershell
.\.venv\Scripts\python.exe -m deepshape.research cran --out cran_trial --limit 10
.\.venv\Scripts\python.exe -m deepshape.research cran --out cran_full --archives --workers 3
.\.venv\Scripts\python.exe -m deepshape.research literature "probability distribution family" --rows 100
.\.venv\Scripts\python.exe -m deepshape.research extract article.txt
```

المسح الكامل لم يُنفذ هنا؛ قد يتطلب مساحة كبيرة ووقتًا طويلًا. الفحص الساكن لا يشغّل حزم R، وللتحقق العددي منها استخدم `tools/verify_cran.R` بعد مراجعة الحزمة وتثبيتها في بيئة معزولة. أداة البحث تستخرج بيانات Crossref ومقاطع الصيغ من النص، ولا تستنتج الصيغ الصحيحة تلقائيًا من جميع المقالات. ملف R لم يُختبر محليًا لعدم توفر R.

## النتائج

يوجد في الأرشيف `results_v020` التقرير بصيغ PDF وLaTeX وJSON والأطلس HTML وتدريب الشبكة والمحاكاة والقيم التنبؤية. جميع نتائج المحاكاة أولية، واختبار DKW في التجربة يخص بنكًا ثابتًا محدودًا لا عائلات مستمرة كاملة. راجع README الإنجليزي للشروط التفصيلية.
