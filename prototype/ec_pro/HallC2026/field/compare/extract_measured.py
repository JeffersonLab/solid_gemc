#!/usr/bin/env python3
"""Extract the Hall-probe z-scan from HallC_Permanent_Magnet_Bx_Integral.xlsx.

Sheet "Bx_Integral_X=0", rows 19-419: stepper X (cm), stepper Z (cm),
Hall probe Bx (G). Z_position = stepper Z - Z_center (G2 = 57.95 cm).
Standard library only (no openpyxl needed).

usage: python3 -I extract_measured.py ../HallC_Permanent_Magnet_Bx_Integral.xlsx measured_Bx_vs_z.csv
"""
import sys, zipfile, re
import xml.etree.ElementTree as ET

NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def cells(z, sheet):
    root = ET.fromstring(z.read(sheet))
    out = {}
    for c in root.iter('{%s}c' % NS['m']):
        v = c.find('m:v', NS)
        if v is not None and c.get('t') != 's':
            out[c.get('r')] = float(v.text)
    return out


xlsx, csv = sys.argv[1], sys.argv[2]
with zipfile.ZipFile(xlsx) as z:
    wb = ET.fromstring(z.read('xl/workbook.xml'))
    names = [s.get('name') for s in wb.iter('{%s}sheet' % NS['m'])]
    assert names[1] == 'Bx_Integral_X=0', names
    c = cells(z, 'xl/worksheets/sheet2.xml')

zc = c['G2']
rows = []
r = 19
while 'B%d' % r in c:
    rows.append((c['A%d' % r], c['B%d' % r], c['B%d' % r] - zc, c['C%d' % r]))
    r += 1

with open(csv, 'w') as f:
    f.write('# source: HallC_Permanent_Magnet_Bx_Integral.xlsx, sheet Bx_Integral_X=0\n')
    f.write('# z_cm = stepper_Z - Z_center (%.2f cm); probe on magnet centreline\n' % zc)
    f.write('# stepper_X_cm stepper_Z_cm z_cm Bx_G\n')
    for row in rows:
        f.write('%.3f %.3f %.3f %.3f\n' % row)
print('wrote %d points, Z_center = %.2f cm, spreadsheet BdL = %.1f G cm, Bmax = %.1f G'
      % (len(rows), zc, c['H13'], c['G13']))
