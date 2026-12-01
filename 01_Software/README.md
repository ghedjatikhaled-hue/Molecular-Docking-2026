# مواقع الأدوات الرسمية
روابط مرجعية من تدقيق المرحلة 19؛ لم يجر اختبار التنزيل مجددًا هنا. لا توزع هذه الحزمة البرامج.

- AutoDock Vina: https://github.com/ccsb-scripps/AutoDock-Vina
- RDKit: https://www.rdkit.org/
- Meeko: https://github.com/forlilab/Meeko
- PLIP: https://github.com/pharmai/plip
- ChimeraX: https://www.rbvi.ucsf.edu/chimerax/
- Open Babel: https://openbabel.org/
- PoseBusters: https://github.com/maabuu/posebusters
- Python: https://www.python.org/
- Nilotinib (free base): https://pubchem.ncbi.nlm.nih.gov/compound/644241

إصدارات تجربة Windows التاريخية: Python 3.12.10، RDKit 2025.09.4، Meeko 0.8.0، Vina 1.2.7. لا يعني ذلك أن أحدث الإصدارات متطابقة. لم يختبر Miniforge حرفيًا.

**حالة التثبيت:** سجل Batch04B نجاح تثبيت بيئتين مصححتين ومستقلتين على Linux x86_64 مع Python 3.12؛ القفل التاريخي أخفق في استيراد Meeko لغياب scipy. راجع [أدلة إعادة الإنتاج](../09_Reproducibility/README.md). لم يعتمد تثبيت Windows أو Miniforge، ولا تتضمن هذه المعاينة مثبت البيئة الكامل.

## ملفات البيئة المسجلة (23.05E)
- [science_requirements.txt](science_requirements.txt)
- [plip_requirements.txt](plip_requirements.txt)
هما نسختان مطابقـتان لأدلة Batch04B، وليستا أحدث إصدارات البرامج ولا قفلًا كاملاً ذا بصمات لكل wheel. سجل Batch04B التثبيت على Python 3.12.14 / Linux x86_64. استخدم بيئتين منفصلتين. لتنزيل Vina 1.2.7 وPLIP 2.4.0 ارجع إلى [إصدارات Vina](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.2.7) و[إصدارات PLIP](https://github.com/pharmai/plip/releases). لم تُرفع ملفات البرامج نفسها، ولم يجر اختبار تثبيت جديد في هذه الدفعة.
