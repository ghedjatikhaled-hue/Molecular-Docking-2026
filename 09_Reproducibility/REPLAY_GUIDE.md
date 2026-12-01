# دليل إعادة التشغيل الجزئي — 23.05E

هذه المكتبة التعليمية ترافق الكتاب ولا تعوض أرشيف التجارب الخاص. لم تُنفذ الأوامر أدناه من المستودع وحده في هذه الدفعة. لا تستخدمها لتأكيد الفعالية أو الألفة التجريبية.

## البيئة المسجلة

Linux x86_64، Python 3.12 في Batch04B؛ اختبار إصلاح V4 في 23.04C-FINAL استعمل Python 3.13.5 وVina CLI 1.2.7. حافظ على الفصل بين بيئة science وPLIP بسبب اختلاف الاعتماديات. من جذر نسخة محلية للمستودع، وفي مجلدات جديدة:

```sh
python3.12 -m venv .venv-science
.venv-science/bin/python -m pip install --only-binary=:all: -r 01_Software/science_requirements.txt
.venv-science/bin/python -m pip check
python3.12 -m venv .venv-plip
.venv-plip/bin/python -m pip install --only-binary=:all: -r 01_Software/plip_requirements.txt
.venv-plip/bin/python -m pip check
```

هذه متطلبات البيئة المسجلة وليست توزيعًا للبرامج أو قفلًا ببصمات جميع الاعتماديات. احصل على Vina 1.2.7 من https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7 وPLIP 2.4.0 من https://github.com/pharmai/plip/releases وفق شروطهما. PLIP ليس ضمن ملف متطلبات pip أعلاه؛ استُخدم مصدر PLIP في البيئة المستقلة الأصلية. لا نعد بتطابق تنزيل مختلف مع الأرشيف. بصمة Vina Linux x86_64 المستعمل: f31f774f723bba7bbe6e9d1c47577020eea9a8da16424284c043d22593570644.

## تحضير مكتبة الفصلين 11 و12

المدخل الأصلي يحدد خمس SMILES وحالة البروتنة كما وردت؛ لا يستنتج السكربت حالة البروتنة. اختر مسارات إخراج جديدة:

```sh
.venv-science/bin/python 08_Scripts/CH11/01_prepare_library_v2.py --csv 04_Screening/inputs/educational_compounds.csv --out demo_prepared --seed 20261024
.venv-science/bin/python 08_Scripts/CH11/02_meeko_parameterize_v2.py --prepared demo_prepared --out demo_meeko --meeko .venv-science/bin/mk_prepare_ligand.py
```

## الفرز التعليمي بعد توافر المستقبل المحضر

المستقبل receptor.pdbqt التاريخي (SHA-256: 58b39cbf705c170821931f5cbd1770bb9f4dc4389c4141356a3e6dda5d905ba4) مرفق ضمن حزمة القارئ (راجع مساراتها الفعلية). لا تستبدله بالـPDB الخام أو بمستقبل آخر ثم تدّعِ إعادة إنتاج الرقم التاريخي. حدد مساري Vina والمستقبل بعد الحصول عليهما؛ المثال مشروط بتوافرهما. لا تشغّل عمليتين على مجلد الإخراج نفسه.

```sh
.venv-science/bin/python 08_Scripts/CH12/03_screening_runner_v4_CANDIDATE.py --vina /path/to/vina --receptor /path/to/receptor.pdbqt --config 03_Redocking/inputs/grid_only.txt --meeko-dir demo_meeko --output demo_screening --exploratory --cpu 2 --jobs 1 --exhaustiveness 32 --num-modes 9 --seed 20261024 --limit 1
.venv-science/bin/python 08_Scripts/CH12/03_screening_runner_v4_CANDIDATE.py --vina /path/to/vina --receptor /path/to/receptor.pdbqt --config 03_Redocking/inputs/grid_only.txt --meeko-dir demo_meeko --output demo_screening --exploratory --cpu 2 --jobs 1 --exhaustiveness 32 --num-modes 9 --seed 20261024 --limit 5 --resume
```

حافظ على المعلمات والمدخلات والبصمات؛ ابدأ مجلدًا جديدًا عند تغيير البروتوكول. الاسم CANDIDATE محفوظ للتطابق البايتي مع الأدلة. V4 مقبول في نطاق الاختبارات المسجلة فقط. مستوى المكتبة EXPLORATORY_UNVALIDATED.

## الموارد المتبقية

- المدخلات والوضعيات وتقارير PLIP المختارة مرفقة في حزمة القارئ؛ لا يعني ذلك توزيع جميع مواد الأدلة أو اعتماد جميع adapters.
- Cross-docking وFlexible docking ليسا حزمة تشغيل مكتملة؛ لا تستنتج نجاحًا علميًا عامًا من اختبارات Linux.
- سجل 23.04B يحتوي 25 PASS و3 FAIL و3 BLOCKED. عولج B06 ضمن النطاق المختبر في 23.04C-FINAL دون تغيير السجل التاريخي؛ بقيت ثلاث حزم تجميع تاريخية غير متاحة.
- لا توجد برامج مثبتة أو ملفات الكتاب في هذا المستودع. المستودع عام بموافقة المؤلف؛ لا يُفترض ترخيص جميع الملفات لمجرد إتاحتها.

## تحديث 23.05F
أصبحت المدخلات المحضرة الأساسية، وملفات وضعيات الفرز والاستئناف، وتقارير PLIP متاحة في [حزمة القارئ](Stage23_05F_Reader_Resources_PRIVATE_v1.0.zip). فك الضغط في مجلد مستقل واتبع README_AR.md داخل الحزمة؛ المسارات التاريخية في الدليل أعلاه أمثلة مشروطة، ومسارات الحزمة الفعلية مختلفة. تحقق من SHA256SUMS_05F داخلها. لا يتضمن ZIP البرامج التنفيذية، وتوجد موارد الإرساء المتقاطع والمرن في [سبع حزم مستقلة](../05_Advanced/replay/README.md).
