from io import BytesIO
from zipfile import ZipFile
import struct,hashlib

def classes(data):
    p=0
    def U(n):
        nonlocal p
        c=int.from_bytes(data[p:p+n],'big')
        p+=n
        return c
    assert U(4)==0xcafebabe; minor,major=U(2),U(2)
    cp=[None]*(U(2))
    i=1
    while i<len(cp):
        t=U(1)
        if t==1:
            n=U(2); cp[i]=(t,data[p:p+n].decode('utf-8','replace'));p+=n
        elif t in (3,4):
            cp[i]=(t,U(4),)
        elif t in (5,6):
            cp[i]=(t,U(8),); i+=1
        elif t in (7,8,16,19,20):
            cp[i]=(t,U(2),)
        elif t in (9,10,11,12,17,18):
            cp[i]=(t,U(2),U(2))
        elif t==15:
            cp[i]=(t,U(1),U(2))
        else:
            raise ValueError((i,t))
        i+=1
    def text(i):
        if cp[i] is None: return None
        t,*v=cp[i]
        if t==1:return v[0]
        if t in (7,8):return text(v[0])
        if t==12:return text(v[0])+text(v[1])
        if t in (9,10,11):return text(v[0])+"."+text(v[1])
        return cp[i]
    access,this,super=U(2),U(2),U(2)
    num=U(2); p+=2*num
    methods=[]
    for members in ('fields','methods'):
        for _ in range(U(2)):
            a,n,d,m=U(2),U(2),U(2),U(2)
            for _ in range(m):
                name,l=U(2),U(4); body=data[p:p+l];p+=l
                if members=='methods' and text(name)=='Code':
                    k=struct.unpack('>I',body[4:8])[0]
                    methods.append((text(n),text(d),body[8:8+k]))
    return major,methods,text

def decode(b,text):
    j=0
    op_l={0x10:2,0x11:3,0x12:2,0x13:3,0x14:3,0x84:3,0xa9:2,0xbc:2,0xc5:4,0xc8:5,0xc9:5,0xb9:5,0xba:5}
    op_l.update({i:2 for i in [*range(0x15,0x1a), *range(0x36,0x3b)]})
    op_l.update({i:3 for i in [*range(0x99,0xa9),*range(0xb2,0xb9),0xbb,0xbd,0xc0,0xc1,0xc6,0xc7]})
    while j<len(b):
        op=b[j]
        v=None
        n=op_l.get(op,1)
        if op in (0xaa,0xab):
            t=(j+4)//4*4
            if op==0xaa:
                lo,hi=struct.unpack('>ii',b[t+4:t+12]);n=t-j+12+4*(hi-lo+1)
            else:
                count=struct.unpack('>i',b[t+4:t+8])[0];n=t-j+8+count*8
        elif op==0xc4:
            n=6 if b[j+1]==0x84 else 4
        elif op==0x12:
            v=text(b[j+1])
        elif op in (0x13,0x14,0xbb,0xbd,0xb2,0xb3,0xb4,0xb5,0xb6,0xb7,0xb8,0xb9,0xc0,0xc1):
            v=text(int.from_bytes(b[j+1:j+3],'big'))
        elif 0x99<=op<=0xa8 or op in (0xc6,0xc7,0xc8,0xc9):
            v=j+int.from_bytes(b[j+1:j+n],'big',signed=True)
        yield j,op,v
        j+=n
    assert j==len(b)

def main():
    import argparse,json,re,urllib.request
    from pathlib import Path
    p=argparse.ArgumentParser(description="Audit public source and class-file metadata without running any JAR.")
    p.add_argument("--source-dir", type=Path)
    a=p.parse_args()
    specs=json.loads(Path(__file__).with_name("simulator-sources.json").read_text())["files"]
    data={}
    for key,s in specs.items():
        if a.source_dir:
            v=(a.source_dir/s["filename"]).read_bytes()
        else:
            with urllib.request.urlopen(s["url"],timeout=100) as r:
                v=r.read()
        assert hashlib.sha256(v).hexdigest()==s["sha256"]
        data[key]=v

    z=ZipFile(BytesIO(data["simulator_archive"]))
    binary=z.read("GGIsimulator/lib/kggseq.jar")
    assert hashlib.sha256(binary).hexdigest()==specs["simulator_archive"]["embedded_jar_sha256"]
    jz=ZipFile(BytesIO(binary))
    bn="org/cobi/kggseq/controller/GeneAnnotator.class"
    major, meth,get=classes(jz.read(bn))
    m,=[m for m in meth if m[0]=="diGeneMutationBurdenTest"]
    refs=[(pc,r.split("(",1)[0]) for pc,op,r in decode(m[2],get)
          if isinstance(r,str) and ".caculateResidue" in r]
    assert refs==[(2136,"org/cobi/kggseq/controller/GeneAnnotator.caculateResidueByRIterativeMultiThreadDigene")]
    new="caculateResidueRUNERGeneInteractionThread"
    grid="TNBRegressionTaskInteraction"
    assert not any(k[0]==new for k in meth)
    assert "org/cobi/kggseq/controller/"+grid+".class" not in jz.namelist()
    manifest=jz.read("META-INF/MANIFEST.MF").decode("utf-8")
    assert "Main-Class: org.cobi.kggseq.NewCUIApp" in manifest

    gz=ZipFile(BytesIO(data["interaction_source_archive"]))
    base="src/org/cobi/kggseq/controller/"
    assert base+grid+".java" in gz.namelist()
    newer=gz.read(base+"GeneAnnotator.java").decode("utf-8")
    assert re.search(r"public double\[\] "+new+r"\(",newer)
    assert "double[] residueCounter = "+new+"(" in newer.split("public List<String[]> diGeneMutationBurdenTest",1)[1]

    raw=z.read("GGIsimulator/src/SimulationMain.java").decode("utf-8")
    s=raw.split("public static void main(",1)[1].split("public void samplingDigeneRUNNER4Power(",1)[0]
    main_src=re.sub(r"/\*.*?\*/|//[^\r\n]*","",s,flags=re.S)
    assert "jm.runinStratifiedPop(kggseqPath, vcfPath, outPath);" in main_src
    assert not any("jm."+x+"(" in main_src for x in ("samplingDigeneRUNNER4Power", "samplingDigeneRUNNER4type1error"))
    pd=raw.split("public void samplingDigeneRUNNER4Power(",1)[1].split("public ",1)[0]
    assert re.search(r'String prefix = "sub";',pd)
    assert re.search(r'File runnerResult=new File\(outFolder \+ "digeneRUNNER\.simu" \+ sampleSize \+ "\." \+ prefix \+ s\+"\.digene\.mutationburden\.case\.txt"\);',pd)
    assert re.search(r'if\(runnerResult.exists\(\)\)\{\s*continue;',pd)
    assert "runDigeneRUNNER4Power(kggseqPath, outputVCFFile, outputPedFile, resultPrefix, maf);" in pd
    assert 'outputSimuVCFFile(vcfPath, genePosMap, varpairInfo, selectedCases, selectedControls, OR, prevelence, freqs, modelType, outputVCFFile);' in pd
    assert pd.index('runnerResult.exists()') < pd.index('outputSimuVCFFile(')
    assert 'String[] selectedCases = new String[sampleSize];' in pd
    assert 'selectedControls = new String[sampleSize];' in pd
    arm_sizes = [500,1000,1500,2000]
    assert "MersenneTwister64(new java.util.Date())" in raw
    assert "Collections.shuffle(sudjectsList);" in pd
    assert 'kggseqPath + "kggseq.jar' in raw

    def cache_key(directory,n,rep,**_):
        return f"{directory}digeneRUNNER.simu{n}.sub{rep}.digene.mutationburden.case.txt"

    initial={cache_key("common/",n,r,OR=5,MAF=.01,model=1)
             for n in arm_sizes for r in range(100)}
    variants={"OR_changed":{"OR":10,"MAF":.01,"model":1},
              "MAF_changed":{"OR":5,"MAF":.005,"model":1},
              "model_changed":{"OR":5,"MAF":.01,"model":2}}
    tests={}
    for k,design in variants.items():
        def hits(dir):
            return sum(cache_key(dir,n,r,**design) in initial
                       for n in arm_sizes for r in range(100))
        tests[k]={"same_output_directory_cached":hits("common/"),
                  "distinct_output_directory_cached":hits("independent/")}
    assert all(v=={"same_output_directory_cached":400,"distinct_output_directory_cached":0} for v in tests.values())
    print(json.dumps({"simulator_main_active_dispatch":"runinStratifiedPop",
      "listed_power_and_type_I_entrypoints_in_main":"commented in frozen archive",
      "conditional_power_cache_control":tests,
      "cache_key_fields":["output_directory","per_arm_sample_size","replicate_number"],
      "synthetic_per_arm_inputs":arm_sizes,
      "embedded_jar":{"class_version":major,"gene_annotator_sha256":hashlib.sha256(jz.read(bn)).hexdigest(),
                      "method_reference_in_diGeneMutationBurdenTest":refs,
                      "new_final_method_in_embedded_class":False,"grid_task_in_embedded_jar":False},
      "published_source_zip":{"new_final_method":new,"has_new_grid_task":True}},
      sort_keys=True,indent=2))


if __name__=="__main__":
    main()
