#!/usr/bin/env python3
"""Extract raw interaction attributes from PLIP XML for HUMAN review (no inference)."""
from __future__ import annotations
import argparse,csv,xml.etree.ElementTree as ET
from pathlib import Path

def read_plip(xml_path:Path):
    root=ET.parse(xml_path).getroot(); rows=[]
    for site in root.findall('.//bindingsite'):
        sid=site.attrib.get('id','')
        for container in site.findall('.//interactions'):
            for group in container:
                for inter in group:
                    row={'binding_site':sid,'category':group.tag,'interaction_id':inter.attrib.get('id','')}
                    for child in inter:
                        # Preserve native PLIP fields, never rename distances with inferred semantics
                        if len(child)==0:row[child.tag]=child.text or ''
                    rows.append(row)
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    rows=read_plip(a.input);keys=['binding_site','category','interaction_id']+sorted({k for r in rows for k in r if k not in ('binding_site','category','interaction_id')})
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('w',newline='',encoding='utf-8-sig') as fh:
        w=csv.DictWriter(fh,fieldnames=keys);w.writeheader();w.writerows(rows)
    print(f'PLIP_XML_ROWS={len(rows)}; REVIEW RAW REPORT AND INTERACTION GEOMETRY BEFORE PUBLICATION')
if __name__=='__main__':main()
