#!/usr/bin/env python3
"""Extract evidence cells from the public SILCODE supplement.

Use python3 extract_bh.py ORIGINAL_PUBLIC_DOCX. For the NLM copy that lacks
its ZIP directory, validate word/document.xml from the self-contained local
entry using the archive's stored member length and CRC. No image recovery.
"""
import hashlib
from pathlib import Path
import json
import struct
import sys
import xml.etree.ElementTree as E
from zipfile import BadZipFile, ZipFile
import zlib

NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
GROUPS=("Overall","CU","CI")
NAMES=("S1","S2","S3","S4","S5","S6")
HEADER=struct.Struct("<4s5H3I2H")


def document_bytes(path):
    try:
        with ZipFile(path) as archive:
            return archive.read("word/document.xml")
    except BadZipFile:
        data=Path(path).read_bytes()
        offset=0
        while data[offset:offset+4]==b"PK\x03\x04":
            (_,_,flags,method,_,_,crc,packed_size,unpacked_size,name_length,
             ext_length)=HEADER.unpack_from(data,offset)
            start=offset+HEADER.size
            name=data[start:start+name_length]
            start+=name_length+ext_length
            assert flags & 8 == 0, "Local entry defers its size to a trailing descriptor."
            end=start+packed_size
            if name==b"word/document.xml":
                packed=data[start:end]
                xml=zlib.decompress(packed,-zlib.MAX_WBITS) if method==8 else packed
                assert len(xml)==unpacked_size and zlib.crc32(xml)==crc
                return xml
            offset=end
        raise ValueError("The public object offered no complete word/document.xml member.")


def records(xml):
    r=E.fromstring(xml)
    assert len(r.findall("w:body/w:tbl",NS))==6
    ret={}
    for key,tab in zip(NAMES,r.findall("w:body/w:tbl",NS)):
        raw=[]
        for row in tab.findall("w:tr",NS):
            raw.append([
                "".join(v.text or "" for v in c.findall(".//w:t",NS)).strip()
                for c in row.findall("w:tc",NS)
            ])
        if key=="S4":
            ret[key]=[dict(zip(("cutoff","sensitivity","specificity","ppv","npv","youden"),
                               (v.replace(" ","") for v in row))) for row in raw[1:]]
            continue
        rows=[]
        for row in raw[2:]:
            assert len(row)==13, row
            z={"outcome":row[0]}
            for i,g in enumerate(GROUPS):
                z[g]=dict(zip(("beta","se","p","q"),(v.replace(" ","") for v in row[1+4*i:5+4*i])))
            rows.append(z)
        ret[key]=rows
    return ret


if __name__=="__main__":
    raw=document_bytes(sys.argv[1])
    print(json.dumps({"word_document_xml_sha256":hashlib.sha256(raw).hexdigest(),
                      "tables":records(raw)},indent=2,ensure_ascii=False))
