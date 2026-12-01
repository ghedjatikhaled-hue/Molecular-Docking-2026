# تحليل تفاعلات البروتين والربيطة

يتناول هذا القسم تحليل التفاعلات الجزيئية باستخدام PLIP وقراءة هندسة الروابط الهيدروجينية.

## الموارد

- [جدول أعداد التفاعلات](results/PLIP_Interaction_Counts.csv)
- [جدول هندسة الروابط الهيدروجينية](results/Hydrogen_Bond_Geometry.csv)
- [تقارير PLIP الأصلية بصيغة XML والمدخلات المختارة](../09_Reproducibility/Stage23_05F_Reader_Resources_PRIVATE_v1.0.zip)
- [سكربت استخراج بيانات XML](../08_Scripts/CH16/ch16_extract_plip_xml.py)

حُللت ثلاث حالات باستخدام PLIP 2.4.0 على Linux: Imatinib المرجعي، ووضعية Imatinib الناتجة على Windows، ووضعية Nilotinib الناتجة على Linux.

رُصد جسران ملحيان محتملان في حالتين، دون تأكيدهما بدليل الشحنة الرسمية. وتختلف أعداد بعض التفاعلات بحسب معايير أدوات التحليل. لا تتضمن الحزمة جلسات ChimeraX أو صوره.

[النتائج التفصيلية وحدود تفسيرها](../09_Reproducibility/README.md)
