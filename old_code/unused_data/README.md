# Unused data files / Неиспользуемые файлы данных

Files moved out of `pyprolet/data/` because neither ATLANTIDA nor PROLET
reads them (checked with `strace` on all components, Earth models and
options). They are kept for reference and are not installed.

Файлы перенесены из `pyprolet/data/`, так как ни ATLANTIDA, ни PROLET их
не читают (проверено через `strace` по всем компонентам, моделям Земли и
опциям). Сохранены для истории и не устанавливаются.

* `GETPARAM/` — Windows GUI resources of the original suite (.rc, .fd, .APS);
* `common/*.chm, *.docx, *.hhp, *.mht` — help files of the original suite;
  `PRILIV-*.grf`, `18002049.*`, `19602034.kof`, `DE403XYZ.txt`,
  `COORDINS.lst`, `WAVE-B.LST_`, `deltaT.docx` — files of other programs or
  backups;
* `DELTAFACTR/AK135_*_F.txt`, `*_QPREM.txt` — delta-factor variants not
  referenced by the code;
* `DELTA_LAT/KF_*` (~400 MB) — tables of the Love number code removed from
  ATLANTIDA; `*_OLD.txt`, `*_K.txt`, `nu.txt`, `proverka.txt`,
  `IASP_koef_NEW_H_and_L_NO_RESONANCE_WORK.txt` — old or test tables;
  `LAT.txt`, `MODEL.txt`, `DELTA.txt` — files written by the original at run
  time; `DELTA_LAT.*`, `Project1.*` — Borland C++ Builder project files.
