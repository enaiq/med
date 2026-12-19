"""Reproduce HyperSTAR source equivalence, incidence control and survival plot direction."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
import ast, io, json, os, re, subprocess, tempfile, zipfile
import numpy as np
from PIL import Image

S=json.loads(Path(__file__).with_name("sources.json").read_text())

def request(url, *, post=False):
    h={"User-Agent":"published-research-audit/1.0"}
    with urlopen(Request(url,data=b"" if post else None,headers=h), timeout=75) as f:
        return f.read()

def inputs(source_dir):
    data={}
    for name,m in S["frozen"].items():
        if source_dir:
            data[name]=(source_dir/name).read_bytes()
        elif name=="HyperSTAR-BioCode-1.0.zip":
            # Follow the normal public file download linked by the BioCode release page.
            stage=json.loads(request(m["public_token_endpoint"],post=True))
            token=stage["result"]["token"]
            data[name]=request(m["file_url_pattern"].format(token=quote(str(token),safe="%")))
        else:
            data[name]=request(m["url"])
        if sha256(data[name]).hexdigest()!=m["sha256"]:
            raise ValueError(f"Frozen source changed: {name}")
    return data

def bodyfunc(module, name):
    return next(n for n in module.body if isinstance(n,ast.FunctionDef) and n.name==name)

def count_call(n, name):
    return sum(isinstance(x,ast.Call) and (getattr(x.func,"id",None)==name or
                                          getattr(x.func,"attr",None)==name) for x in ast.walk(n))

def calls(n, label):
    return sorted([t for t in ast.walk(n) if isinstance(t,ast.Call) and
                   (getattr(t.func,"attr",None)==label or getattr(t.func,"id",None)==label)],
                  key=lambda t:t.lineno)

def assignment(n, var, rhs=None):
    return next(x for x in ast.walk(n) if isinstance(x,ast.Assign)
                and any(isinstance(t,ast.Name) and t.id==var for t in x.targets)
                and (rhs is None or ast.unparse(x.value)==rhs))

def implementations(raw):
    with zipfile.ZipFile(io.BytesIO(raw["code.zip"])) as G, zipfile.ZipFile(io.BytesIO(raw["HyperSTAR-BioCode-1.0.zip"])) as B:
        git=S["github_commit"]
        p=f"HyperSTAR-{git}/"
        files_gh={k:G.read(p+k) for k in ("HgatNet.py","train_HyperSTAR.py","utils.py","README.md")}
        files_bio={k:B.read("HyperSTAR/"+k) for k in ("HgatNet.py","main_HGAT.py")}
        assert [n for n in B.namelist() if not n.endswith("/")]==["HyperSTAR/HgatNet.py","HyperSTAR/main_HGAT.py"]
    assert files_gh["HgatNet.py"]==files_bio["HgatNet.py"]
    h=ast.parse(files_gh["HgatNet.py"])
    gh=ast.parse(files_gh["train_HyperSTAR.py"])
    util=ast.parse(files_gh["utils.py"])
    bio=ast.parse(files_bio["main_HGAT.py"])
    t=bodyfunc(gh,"train_HyperSTAR")
    paired=next(n for n in h.body if isinstance(n,ast.ClassDef) and n.name=="GATLayer")
    v=calls(paired,"GATConv")[0]
    assert len(v.args)==2 and not v.keywords  # edge_dim remains default
    classes={n.name:n for n in h.body if isinstance(n,ast.ClassDef)}
    n_enc=count_call(classes["Encoder"],"GATLayer")
    n_dec=count_call(classes["SimpleDecoder"],"Linear")
    assert n_enc==n_dec==2 and not count_call(classes["SimpleDecoder"],"GATLayer")
    out={}
    for label,f in (("GitHub_train_HyperSTAR",t),("BioCode_main_HGAT",bio)):
        k=calls(f,"from_feature_kNN")[0]
        assert ast.unparse(k.args[0])=="torch.LongTensor(adata.obsm['spatial'])"
        assert len(calls(f,"from_feature_kNN"))==1
        lin=calls(f,"process_data")[0]
        assert k.lineno<lin.lineno
        assert assignment(f,"W","np.eye(G.H.shape[1])").lineno<lin.lineno
        assert assignment(f,"A","A2.dot(H_csr.T)").lineno<lin.lineno
        mse=calls(f,"mse_loss")
        assert ast.unparse(mse[0])=="F.mse_loss(outputs, features)"
        out[label]={"coordinate_hyperedges_line":k.lineno,
                    "identity_initial_weight_line":assignment(f,"W").lineno,
                    "projection_graph_line":assignment(f,"A").lineno,
                    "expression_loaded_after_projection_line":lin.lineno,
                    "gradient_mse_line":mse[0].lineno}
    assert not any(isinstance(x,ast.Return) for x in ast.walk(t))
    assert not re.search(rb"\.obsm\[['\"]HyperSTAR['\"]\]\s*=|save\(",files_gh["train_HyperSTAR.py"])
    cluster=bodyfunc(util,"mclust_R")
    assert any(isinstance(n,ast.Constant) and n.value=="HyperSTAR" for n in cluster.args.defaults)
    assert len(calls(t,"mclust_R"))==0
    assert len(calls(bio,"adjusted_rand_score"))==1
    gg=calls(bio,"adjusted_rand_score")[0]
    assert [ast.unparse(x) for x in gg.args]==["obs_df['mclust']","obs_df['Ground Truth']"]
    # The earlier write stores a column; the read into ARI is after the training loop.
    hits=sorted((v.lineno, type(v.ctx).__name__) for v in ast.walk(bio)
                if isinstance(v,ast.Subscript) and isinstance(v.slice,ast.Constant)
                and v.slice.value=="Ground Truth")
    assert gg.lineno==max(x[0] for x in hits) and gg.lineno>calls(bio,"step")[0].lineno
    sid=assignment(bio,"section_id")
    k=ast.literal_eval(assignment(bio,"k_list").value)
    hvg=ast.literal_eval(assignment(bio,"topgenes_num_list").value)
    assert ast.literal_eval(sid.value)=="151676" and len(k)*len(hvg)==20
    assert len(calls(bio,"argmax"))==0 and len(calls(bio,"idxmax"))==0
    assert any(ast.unparse(z.args[0])=="'ARI_df.xlsx'" for z in calls(bio,"to_csv"))
    return {"author_model":out,
            "identical_HgatNet_py_sha256":sha256(files_gh["HgatNet.py"]).hexdigest(),
            "released_encoder_pairwise_GAT_layer_count":n_enc,
            "released_decoder_linear_layer_count":n_dec,
            "released_decoder_hypergraph_layer_count":0,
            "GitHub_function_has_no_explicit_return_or_obsm_write":True,
            "BioCode_ground_truth_access":hits,
            "BioCode_clustering_k_and_HVG_grid":[k,hvg],"BioCode_grid_cells":len(k)*len(hvg),
            "BioCode_section":ast.literal_eval(sid.value),
            "BioCode_cluster_count":7,
            "BioCode_reports_post_training_ARI_with_no_automated_argmax":True}

def pyg_and_graph(raw):
    src=raw["pyg-gat-2.6.1.py"].decode()
    p=ast.parse(src)
    klass=next(n for n in p.body if isinstance(n,ast.ClassDef) and n.name=="GATConv")
    init=bodyfunc(klass,"__init__")
    args=init.args
    offset=len(args.args)-len(args.defaults)
    edge_dim=next(v for a,v in zip(args.args[offset:],args.defaults) if a.arg=="edge_dim")
    assert isinstance(edge_dim,ast.Constant) and edge_dim.value is None
    assert "self.lin_edge = None" in ast.unparse(init)
    e=bodyfunc(klass,"edge_update")
    assert "if edge_attr is not None and self.lin_edge is not None:" in ast.unparse(e)

    # One three-node hyperedge versus three two-node hyperedges.
    H1=np.array([[1.],[1.],[1.]])
    H2=np.array([[1.,1.,0.],[1.,0.,1.],[0.,1.,1.]])
    H3=np.array([[1.,0.],[1.,1.],[0.,1.]])
    def project(H):
        return H@np.diag(1/H.sum(axis=0))@H.T
    A,B,C=map(project,(H1,H2,H3))
    ai,bi,ci=[np.transpose(np.nonzero(x)) for x in (A,B,C)]
    assert np.array_equal(ai,bi) and not np.array_equal(A,B) and not np.array_equal(ai,ci)
    # Confirm standard PyG retains edge features only when an edge projection was built.
    return {"tag":"2.6.1","edge_dim_default":None,"uses_edge_attributes_only_if_lin_edge_exists":True,
            "synthetic_group_cardinalities":[H.sum(axis=0).astype(int).tolist() for H in (H1,H2,H3)],
            "synthetic_projected_weights":[x.round(9).tolist() for x in (A,B,C)],
            "synthetic_directed_nonzero_entries_including_diagonal":[len(ai),len(bi),len(ci)],
            "first_two_same_binary_support":True,"last_support_distinguished":True}

def original_checks(raw):
    root=ET.fromstring(raw["PMC13317993.1.xml"])
    all_prose=" ".join("".join(root.itertext()).split())
    assert "low expression of these ten signature genes correlated with shorter overall survival" in all_prose
    assert "we use three hypergraph attention layers" in all_prose
    assert "After applying three layers of hypergraph attention networks" in all_prose
    assert "Using these annotations as the ground truth" in all_prose
    assert "12 human DLPFC sections from 3 individuals" in all_prose
    captions=""
    with zipfile.ZipFile(io.BytesIO(raw["qzaf128_supplementary_data.zip"])) as z:
        items=sorted(z.namelist())
        assert items==["Supplementary figure S1-S29.pdf","Supplementary material captions.docx"]
        with zipfile.ZipFile(io.BytesIO(z.read("Supplementary material captions.docx"))) as o:
            root_c=ET.fromstring(o.read("word/document.xml"))
            captions="\n".join("".join(n.text or "" for n in line.findall(".//{*}t"))
                               for line in root_c.findall(".//{*}p"))
            assert re.search(r"Figure S16\s+The result of HyperSTAR on DLPFC dataset sections 151573.151676",captions)
    return {"article_encoder_and_decoder_claim_hypergraph_layers_each":3,
            "article_DLPFC_sections":12,"article_DLPFC_donors":3,
            "article_supplement_S16_contains_151676":True,
            "listed_publisher_supplement_members":items,
            "article_prose_shorter_OS_group":"Low","figure_legend_manual_transcription":{"high":"red","low":"blue"},
            "figure_log_rank_p_display_manual_transcription":.028}

def figure_direction(raw, scratch):
    with tempfile.TemporaryDirectory(dir=scratch) as path:
        out=Path(path)/"fig4"
        cmd=["pdfimages","-f","10","-l","10","-j","-",str(out)]
        subprocess.run(cmd,input=raw["PMC13317993.1.pdf"],check=True,stdout=subprocess.DEVNULL)
        native=out.with_name("fig4-000.jpg").read_bytes()

    def audit(payload):
        img=Image.open(io.BytesIO(payload)).convert("RGB")
        pix=np.asarray(img,dtype=int)
        sx=img.size[0]/682.;sy=img.size[1]/999.
        points=[(50,505,565,675),(100,534,579,687),(150,563,604,698),(195,589,610,698)]
        out=[]
        for tm,x,lo,hi in points:
            y0=round(lo*sy); y1=round(hi*sy)
            v=pix[y0:y1,round((x-1)*sx):round((x+2)*sx)]
            r,g,b=(v[:,:,j] for j in range(3))
            high=np.where(((r-g)>65)&((r-b)>65))[0]
            low=np.where(((b-g)>65)&((b-r)>65))[0]
            yy=lambda indices:round((y0+float(np.median(indices)))/sy,5)
            assert len(high) and len(low) and yy(high)>yy(low)
            out.append({"approx_month":tm,"low_blue_y":yy(low),"high_red_y":yy(high),
                        "vertical_pixel_gap_in_682x999_frame":round(yy(high)-yy(low),5)})
        return {"figure_shape":list(img.size),"points":out}
    return {"publisher_figure4_JPEG":audit(raw["fig4.jpg"]),
            "publisher_figure4_embedded_in_page_10_PDF":audit(native),
            "direction_metric":"Pixel y increases downwards; lower y means higher displayed survival. Approximate x-axis months 50,100,150,195."}

def main():
    p=ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--scratch",type=Path,default=Path(os.environ.get("HYPERSTAR_SCRATCH",str(Path.cwd()))))
    a=p.parse_args()
    data=inputs(a.source_dir)
    out={"released_implementations":implementations(data),
         "pyg_and_synthetic_hyperedges":pyg_and_graph(data),
         "published_definitions":original_checks(data),
         "survival_curve_colour_and_y":figure_direction(data,a.scratch)}
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))

if __name__=="__main__":
    main()
