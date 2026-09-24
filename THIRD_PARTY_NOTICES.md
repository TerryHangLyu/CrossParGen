# Third-party notices

CrossParGen is distributed under Apache-2.0. The following external projects and
bundled data retain their own licenses. This file is informational and does
not replace the corresponding upstream license text.

## LigParGen 2.1

The LigParGen compatibility backend, parsers, and OPLS-to-GROMACS conversion
work were developed with reference to the MIT-licensed LigParGen 2.1 project:

https://github.com/Isra3l/ligpargen

LigParGen is not bundled with CrossParGen. When a user selects the LigParGen backend,
CrossParGen calls the user's separately installed copy. The upstream notice is:

```text
MIT License

Copyright (c) 2020 Israel Cabeza de Vaca Lopez

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## CL&P-derived pyridinium data

The source-pinned CL&P-derived files under
`crosspargen/data/clp_pyridinium/` are redistributed under their upstream
MIT license. That directory contains both `LICENSE` and `SOURCE.json`, which
records the upstream repository, commit, and file checksums.

## PolyConstruct / PolyConf

PolyConf is installed as an external dependency from the MIT-licensed
PolyConstruct project and is not copied into this repository:

https://github.com/OMaraLab/polyconstruct

Users should also cite the PolyConstruct publication identified in the
upstream repository when PolyConf contributes to their model construction.

## BOSS and ORCA

BOSS and ORCA are external programs and are not redistributed by CrossParGen. Users
must obtain and run them under the terms supplied by their respective
developers. Apache-2.0 licensing of CrossParGen does not grant any right to either
external program or its databases.

The BOSS developers currently describe BOSS 5.1 as free for academic use.
That statement is not an open-source license and does not establish a general
commercial-use right. Users are responsible for obtaining the authorization
appropriate to their institution and intended use directly from the BOSS
rights holder.
