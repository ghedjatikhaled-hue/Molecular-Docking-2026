# إعادة الإرساء والتحقق باستخدام RMSD

يضم هذا القسم الموارد اللازمة لدراسة استرداد الوضعية البلورية للـ Imatinib ومقارنة نتائج الإرساء.

## ملفات التطبيق

- [إعدادات صندوق البحث لبنية 1IEP](inputs/grid_only.txt)
- [المدخلات المحضرة والوضعيات المرجعية](../09_Reproducibility/Stage23_05F_Reader_Resources_PRIVATE_v1.0.zip)
- [جداول نتائج Linux وWindows](results/)
- [RMSD للوضعيات الأربع](results/Batch04B_per_pose_rmsd.csv)
- [اختبارات جودة الوضعيات باستخدام PoseBusters](results/Batch04B_posebusters_selected_tests.csv)

## النتيجة المرجعية

باستخدام AutoDock Vina 1.2.7 والبذرة 20261024 على Linux، بلغت قيمة RMSD لأفضل وضعية 0.3606 Å دون محاذاة إضافية للربيطة. اجتازت الوضعيات المختارة 28 اختبارًا من PoseBusters لكل بذرة من ثلاث بذور.

لا يعمم صندوق 1IEP على مستقبلات أخرى. ولا يحسب RMSD بلوري لـ Nilotinib دون مرجع مطابق. راجع [المنهجية وحدود التحقق](../09_Reproducibility/README.md).
