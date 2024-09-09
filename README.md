# pyAtlantida

Atlantida software for Python

Desctiption for package

## Install

For build Python module from Fotran source:

    python -m numpy.f2py -c -m mprolet mprolet.f90

For build Python module from cpp source:

    c++ -O3 -Wall -shared -std=c++11 -fPIC $(python3 -m pybind11 --includes) atlantida.cpp -o atlantida$(python3-config --extension-suffix)

## Usage

For usage 

## License

Unknown
