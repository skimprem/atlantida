Версия проекта до рефакторинга (состояние на конец 2024 г., Python-порт).
Файлы перенесены сюда без изменений, чтобы сохранить оригиналы:

src/atlantida.cpp    - ATLANTIDA (C++, Боярский, Спиридонов) с модулем pybind11;
                       включает незакоммиченную правку из рабочей копии.
src/mprolet.f90      - PROLET (Fortran, на основе ETERNA Венцеля), модули inout
                       и routines для f2py (модуль mprolet).
src/main.f90         - консольная программа prolet.
src/asscii_find.ipynb- вспомогательный блокнот.
build_files/         - Makefile, meson.build, pyproject.toml, README.md прежней сборки.
pyprolet/            - прежняя Python-обёртка (core.py, __init__.py).
test/                - прежние примеры запуска (run.sh, run.py, atlantida.conf).

Сборка оригиналов для получения эталонных результатов:
    sh tests/regression/build_original.sh build/original
(main.f90 при этом копируется с исправленными форматами вывода, иначе
gfortran >= 13 останавливает программу ошибкой "Missing comma between
descriptors").

Новая версия: src/atlantida (C++), src/prolet (Fortran), см. README.md.
