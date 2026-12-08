"""Write an SVG from velocity vector paths stored in compressed JSON.

Coordinates are PDF page points, with the origin at the top left.
"""
import argparse,gzip,json,xml.etree.ElementTree as ET
from pathlib import Path

def obj_to_node(d):
 e=ET.Element(d['tag'],d['attrs']);e.text=d['text'];e.tail=d['tail']
 for c in d['children']:e.append(obj_to_node(c))
 return e

def main():
 p=argparse.ArgumentParser();p.add_argument('source');p.add_argument('output');a=p.parse_args()
 with gzip.open(a.source,'rt') as f:z=json.load(f)
 if z['schema']!='historical-pdf-vector-source-v1':raise ValueError('Unknown source schema')
 ET.register_namespace('','http://www.w3.org/2000/svg')
 ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
 root=obj_to_node(z['vector_tree'])
 Path(a.output).write_bytes(ET.tostring(root,encoding='utf-8',xml_declaration=True))
 print(f"Saved {a.output}; page {z['page_width_pt']} x {z['page_height_pt']} pt")
if __name__=='__main__':main()
