# RES-REDOCKING — إعادة الإرساء وRMSD

[جداول النتائج المرجعية المحفوظة](results/) — نتائج تاريخية Linux وWindows، وليست تشغيلًا جديدًا. لا يُحسب RMSD لـ Nilotinib دون مرجع بلوري مطابق. المدخلات والوضعيات المختارة متاحة في حزمة القارئ؛ حدود التحقق محفوظة.

**تحديث 23.05C:** إعادة Linux CLI في Batch04B (Vina 1.2.7، seed 20261024) أعطت PDBQT مطابقًا بايتًا للمرجع التاريخي وRMSD لأول وضعية 0.3606 Å دون fitting. [الأدلة والقيود](../09_Reproducibility/README.md). الجداول الأصلية محفوظة دون تعديل.

## 23.05E — موارد إضافية مطابقة للأرشيف
- [grid_only.txt](inputs/grid_only.txt): صندوق 1IEP التاريخي، ليس صندوقًا عامًا لكل مستقبل.
- [RMSD الوضعيات الأربع المعاد تشغيلها](results/Batch04B_per_pose_rmsd.csv): seed 20261024، no fitting.
- [PoseBusters — الاختبارات المختارة](results/Batch04B_posebusters_selected_tests.csv): 28/28 لكل بذرة؛ kabsch_rmsd حقل مستقل.
راجع [حزمة القارئ](../09_Reproducibility/Stage23_05F_Reader_Resources_PRIVATE_v1.0.zip) للمدخلات والمرجع والوضعيات المحفوظة وتعليمات استخدامها. لم تُختبر إعادة التشغيل الكاملة من تنزيل عام جديد.
