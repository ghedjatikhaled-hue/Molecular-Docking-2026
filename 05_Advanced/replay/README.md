# حزم الإرساء المتقاطع والمرن

تضم الحزم 84 ملفًا من مدخلات التجارب وإعداداتها ونتائجها. فك ضغط الحزم السبع داخل مجلد مستقل واحد دون استبدال ملفات سابقة. للتحقق من سلامة التنزيل استخدم `sha256sum -c SHA256SUMS` على Linux.

| الحزمة | عدد الملفات |
|---|---:|
| [01_Methods_Rigid](Advanced_01_Methods_Rigid.zip) | 36 |
| [02_Receptor_XT](Advanced_02_Receptor_XT.zip) | 8 |
| [03_Receptor_PF](Advanced_03_Receptor_PF.zip) | 8 |
| [04_Flex_XT_seed_20261024](Advanced_04_Flex_XT_seed_20261024.zip) | 8 |
| [05_Flex_PF_seed_20261024](Advanced_05_Flex_PF_seed_20261024.zip) | 8 |
| [05_Flex_PF_seed_20261025](Advanced_05_Flex_PF_seed_20261025.zip) | 8 |
| [05_Flex_PF_seed_20261026](Advanced_05_Flex_PF_seed_20261026.zip) | 8 |

تشمل النتائج ثماني عمليات إرساء فعلية (4 rigid و4 flex_T315)، مستقبلين معادَي البناء، المرجع البلوري 1IEP، الربيطة Imatinib، إعدادات الصندوق، الوضعيات وملخصات RMSD والتحقق. RMSD هنا إلى مرجع 1IEP في إطار المحاذاة البروتينية المشتركة وليس إلى ربيطة 1FPU الأصلية PRC. القبول مشروط باسترداد الوضعية؛ لا تحقق تجريبي للألفة، ولا إثبات أفضلية الإرساء المرن. راجع METHODS_PARAMETERS.json وFRAME_AND_RECEPTOR_ACCEPTANCE.json. لم تُختبر إعادة التشغيل الشاملة من تنزيل عام.

راجع [حقوق الموارد](../../RIGHTS.md) و[سجل التحقق](../../09_Reproducibility/TECHNICAL_VALIDATION.md).
