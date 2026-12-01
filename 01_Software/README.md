# البرامج وبيئة العمل

تُستخدم الأدوات الآتية في التطبيقات العملية للكتاب. نزّل البرامج من مواقعها الرسمية وفق تراخيصها.

| الأداة | الموقع الرسمي |
|---|---|
| AutoDock Vina | [الإصدارات](https://github.com/forlilab/AutoDock-Vina/releases) |
| RDKit | [الموقع](https://www.rdkit.org/) |
| Meeko | [المستودع](https://github.com/forlilab/Meeko) |
| PLIP | [المستودع](https://github.com/pharmai/plip) |
| ChimeraX | [الموقع](https://www.rbvi.ucsf.edu/chimerax/) |
| Open Babel | [الموقع](https://openbabel.org/) |
| PoseBusters | [المستودع](https://github.com/maabuu/posebusters) |
| Python | [الموقع](https://www.python.org/) |
| Nilotinib (free base) | [PubChem](https://pubchem.ncbi.nlm.nih.gov/compound/644241) |

## متطلبات التشغيل

- [البيئة العلمية](science_requirements.txt)
- [بيئة تحليل التفاعلات](plip_requirements.txt)
- [دليل إعداد البيئتين](../09_Reproducibility/REPLAY_GUIDE.md)

استُخدمت بيئتان منفصلتان على Linux x86_64 مع Python 3.12.14، وVina 1.2.7 وPLIP 2.4.0. وفي تجارب Windows استُخدم Python 3.12.10 وRDKit 2025.09.4 وMeeko 0.8.0 وVina 1.2.7.

ملفات المتطلبات توثّق الإصدارات المستخدمة، وليست قفلًا كاملًا ببصمات كل الاعتماديات. لم يُعتمد اختبار تثبيت Windows أو Miniforge بصورة مستقلة. راجع [النتائج والتحقق العلمي](../09_Reproducibility/README.md).
