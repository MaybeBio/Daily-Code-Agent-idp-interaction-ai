"""Tests for the neighbour-distance/FND module.
Set NDIST_MODULE to its dotted import path before running pytest.
"""
import importlib
import os
import json
import numpy as np
import pandas as pd
import pytest
from scipy import stats

@pytest.fixture(scope='module')
def m():
    return importlib.import_module(os.environ.get('NDIST_MODULE', 'idr_diverge.distances.compute_ndist'))

@pytest.fixture
def base():
    return pd.DataFrame([['HUMAN_A00000_IDR_1_20',1.,0.], ['HUMAN_B00000_IDR_1_20',0.,1.], ['HUMAN_C00000_IDR_1_20',-1.,0.]])

@pytest.fixture
def orth():
    return pd.DataFrame([['MOUSE1_A00000_IDR_1_20',1.,0.], ['MOUSE2_B00000_IDR_1_20',0.,1.], ['RAT1_A00000_IDR_1_20',0.,1.], ['RAT2_B00000_IDR_1_20',-1.,0.]])

def test_parse_ids(m):
    d=m._parse_ids(['HUMAN_A00000_IDR_1_20','ENSMUSP123_B00000_IDR_2_30'])
    assert d['__species'].tolist()==['HUMAN','ENSMUSP']
    assert d['__ensembl_id'].tolist()==['HUMAN','ENSMUSP123']
    assert d['__genes'].tolist()==['A00000','B00000']
    assert d['__gpos'].tolist()==['A00000_IDR_1_20','B00000_IDR_2_30']

@pytest.mark.parametrize('size,expected',[(1,[[1],[2],[3]]),(2,[[1,2],[3]]),(5,[[1,2,3]])])
def test_chunk_list(m,size,expected):
    assert m.chunk_list([1,2,3],size)==expected
    assert m.chunk_list([],size)==[]

def test_load_csv(m,tmp_path,base):
    p=tmp_path/'emb.csv'; base.to_csv(p,index=False,header=False)
    pd.testing.assert_frame_equal(m._load_embeddings(p),base)

def test_load_h5_dispatch(m,tmp_path,base,monkeypatch):
    p=tmp_path/'emb.h5'; p.touch()
    monkeypatch.setattr(m,'embedding_h5_to_dataframe',lambda path: base.copy())
    pd.testing.assert_frame_equal(m._load_embeddings(p),base)

def test_invalid_embedding_extension(m,tmp_path):
    with pytest.raises(ValueError): m._load_embeddings(tmp_path/'x.txt')

def test_load_ortholog_file(m,tmp_path,orth):
    p=tmp_path/'orth.csv'; orth.to_csv(p,index=False,header=False)
    pd.testing.assert_frame_equal(m._load_ortholog_embeddings(p,['A']),orth)

def test_load_ortholog_directory(m,tmp_path,orth,monkeypatch):
    a=tmp_path/'A.csv'; b=tmp_path/'B.csv'
    orth.iloc[:2].to_csv(a,index=False,header=False); orth.iloc[2:].to_csv(b,index=False,header=False)
    monkeypatch.setattr(m,'find_files_by_prefix',lambda **kw:[b,a])
    pd.testing.assert_frame_equal(m._load_ortholog_embeddings(tmp_path,['A','B']),orth)
    monkeypatch.setattr(m,'find_files_by_prefix',lambda **kw:[])
    with pytest.raises(ValueError): m._load_ortholog_embeddings(tmp_path,['Z'])

def test_missing_ortholog_path(m,tmp_path):
    with pytest.raises(FileNotFoundError): m._load_ortholog_embeddings(tmp_path/'missing',['A'])

@pytest.mark.parametrize('suffix,content',[('.json','{"F": ["A", "B"]}'),('.yaml','F: [A, B]'),('.csv','fam_id,gene\nF,A\nF,B\n'),('.tsv','fam_id\tgene\nF\tA\nF\tB\n')])
def test_family_map(m,tmp_path,suffix,content):
    p=tmp_path/('map'+suffix); p.write_text(content)
    assert m.load_fam_map(p)=={'F':['A','B']}

@pytest.mark.parametrize('obj,depth',[(1,0),({},1),({'a':[1]},1),({'a':{'b':1}},2),({'a':[{'b':{'c':1}}]},3)])
def test_dict_depth(m,obj,depth): assert m.dict_max_depth(obj)==depth

@pytest.mark.parametrize('obj,expected',[({'M':[1]}, {'M':[1]}),({'p':{'M':[1]},'q':{'M':[2]}},{'M':[1,2]}),({'F':{'p':{'M':[1]},'q':{'M':[2]}}},{'F':{'M':[1,2]}})])
def test_load_distance_dict(m,tmp_path,monkeypatch,obj,expected):
    p=tmp_path/'d.pkl'; p.touch()
    monkeypatch.setattr(m,'read_pickle',lambda path:obj)
    def collect(ds):
        out={}
        for d in ds:
            for k,v in d.items(): out.setdefault(k,[]).extend(v)
        return out
    monkeypatch.setattr(m,'collect_values_by_key',collect)
    assert m._load_distance_dict(p)==expected

def test_sorted_background_and_ranks(m):
    dm=np.array([[0.,.2,.2,np.nan],[.2,0.,.5,.8],[.2,.5,0.,.4],[np.nan,.8,.4,0.]])
    bg=np.array([0,1,2]); sorted_bg=m._precompute_background_sorted(dm,bg)
    for i in range(4):
        np.testing.assert_array_equal(sorted_bg[i],np.sort(np.where(np.isnan(dm[i,bg]),np.inf,dm[i,bg])))
        for j in range(4):
            expected=np.inf if np.isnan(dm[i,j]) else np.count_nonzero(dm[i,bg]<dm[i,j])
            assert m._rank_in_row(i,j,dm,sorted_bg)==expected
    assert m.neighbour_dist('a','b',dm,{'a':0,'b':1},sorted_bg)==1

def test_groupwise(m):
    dm=np.array([[0.,1.,2.],[1.,0.,1.],[2.,1.,0.]])
    bg=m._precompute_background_sorted(dm,np.arange(3)); ids={'a':0,'b':1,'c':2}
    expected={('a','b'):1.,('a','c'):2.,('b','c'):1.}
    assert m.neighbour_dist_groupwise_fast(['a','b','missing'],['b','c'],dm,ids,bg,True)==expected
    np.testing.assert_array_equal(m.neighbour_dist_groupwise_fast(['a','b'],['b','c'],dm,ids,bg),[1,2,1])
    assert m.neighbour_dist_groupwise_fast(['missing'],['a'],dm,ids,bg).size==0

def test_ortholog_filter(m):
    ids=['HUMAN_A00000_IDR_1_20','HUMAN_B00000_IDR_1_20','MOUSE1_A00000_IDR_1_20','MOUSE2_A00000_IDR_1_20','MOUSE3_B00000_IDR_1_20','RAT1_A00000_IDR_1_20']
    ref={'ensembl_protein_orthologs':{'ortholog_one2one':['MOUSE1','MOUSE2','MOUSE3','RAT1']},'percent_ids':{'MOUSE1':60,'MOUSE2':90}}
    got=m.filter_ortholog_region_ids(ids,ref,min_species_coverage=1.,min_species=2)
    assert set(got)=={ids[0],ids[1],ids[3],ids[4]}
    assert m.filter_ortholog_region_ids(ids,ref,min_species_coverage=1.,min_species=3)==[]

def test_distance_state(m,base,orth):
    c=m.ComputeNDistanceDict(base); state=c._prepare_extended_dm_state(orth)
    assert list(state.all_ids)==base[0].tolist()+orth[0].tolist()
    assert state.dm.dtype==np.float32
    np.testing.assert_array_equal(state.background_idx,[0,1,2])
    vectors=pd.concat([base,orth]).iloc[:,1:].to_numpy()
    expected=1-vectors@vectors.T # all vectors are unit length
    np.testing.assert_allclose(state.dm,expected,atol=1e-7)
    for i in range(len(vectors)):
        np.testing.assert_array_equal(state.background_sorted_vals[i],np.sort(expected[i,:3]))

def test_single_species(m,base):
    c=m.ComputeNDistanceDict(base)
    np.testing.assert_array_equal(c.between_segment_single_spp(['A00000_IDR_1_20','B00000_IDR_1_20']),[1.,1.])

def test_between_ortholog(m, base, orth):
    base = base.copy()
    base[0] = base[0].str.removeprefix("HUMAN_")
    c = m.ComputeNDistanceDict(base)
    got = c.between_ortholog_divergence(
        ['A00000_IDR_1_20', 'B00000_IDR_1_20'], orth.copy()
    )
    assert dict(got['A00000_IDR_1_20|B00000_IDR_1_20']) == {
        'MOUSE': [1., 1.], 'RAT': [2., 0.]
    }


def test_between_ortholog_redundant_human(m, base, orth):
    background = base.copy()
    background[0] = background[0].str.removeprefix("HUMAN_")
    c = m.ComputeNDistanceDict(background)
    gene_positions = ['A00000_IDR_1_20', 'B00000_IDR_1_20']
    expected = c.between_ortholog_divergence(gene_positions, orth.copy())
    orth_with_human = pd.concat([base, orth], ignore_index=True)
    got = c.between_ortholog_divergence(gene_positions, orth_with_human)
    assert got == expected


def test_between_ortholog_missing_human(m, base, orth):
    c = m.ComputeNDistanceDict(base)
    with pytest.raises(ValueError, match="No human embeddings found"):
        c.between_ortholog_divergence(
            ['A00000_IDR_1_20', 'B00000_IDR_1_20'], orth.copy()
        )


def test_between_ortholog_human_fallback(m, base, orth):
    background = base.iloc[2:].copy()
    background[0] = background[0].str.removeprefix("HUMAN_")
    c = m.ComputeNDistanceDict(background)
    inp = pd.concat([base.iloc[:2], orth], ignore_index=True)
    got = c.between_ortholog_divergence(
        ['A00000_IDR_1_20', 'B00000_IDR_1_20'], inp
    )
    assert dict(got['A00000_IDR_1_20|B00000_IDR_1_20']) == {
        'MOUSE': [0., 0.], 'RAT': [0.5, 0.]
    }


def test_within_ortholog(m,base,orth):
    # Current implementation expects HUMAN IDs in the ortholog input.
    # Use a separate HUMAN reference for C in the base to avoid overlapping IDs.
    c=m.ComputeNDistanceDict(base.iloc[2:].copy())
    inp=pd.concat([base.iloc[:2],orth],ignore_index=True)
    got=c.within_ortholog_divergence(['A00000_IDR_1_20','B00000_IDR_1_20'],inp,group_by_gene=True)
    assert dict(got)=={'A00000_IDR_1_20':{'MOUSE':0.,'RAT':0.},'B00000_IDR_1_20':{'MOUSE':0.,'RAT':.5}}

@pytest.mark.xfail(strict=True,reason='Custom filter params are not assigned')
def test_custom_filter_params(m,base):
    p={'min_species':2}; assert m.ComputeNDistanceDict(base,ortholog_filter_params=p).ortholog_filter_params==p

@pytest.mark.xfail(strict=True,reason='Base-only state ignores custom background IDs')
def test_custom_background(m,base):
    c=m.ComputeNDistanceDict(base,background_ids=[base.iloc[0,0]])
    np.testing.assert_array_equal(c._prepare_extended_dm_state().background_idx,[0])

@pytest.mark.xfail(strict=True,reason='Disabled within-ortholog chunking creates a flat list')
def test_within_no_chunk(m,base,orth):
    c=m.ComputeNDistanceDict(base.iloc[2:].copy()); inp=pd.concat([base.iloc[:2],orth],ignore_index=True)
    got=c.within_ortholog_divergence(['A00000_IDR_1_20'],inp,group_by_gene=True,chunk_size=None)
    assert 'A00000_IDR_1_20' in got

@pytest.mark.xfail(strict=True,reason='Human fallback is a string, not a list')
def test_unprefixed_human_fallback(m,base,orth):
    base=base.copy(); base[0]=base[0].str.replace('HUMAN_','',regex=False)
    c=m.ComputeNDistanceDict(base)
    got=c.within_ortholog_divergence(['A00000_IDR_1_20'],orth.copy(),group_by_gene=True)
    assert got['A00000_IDR_1_20']['MOUSE']==0

@pytest.mark.xfail(strict=True,reason='Empty gene positions return an exception object')
def test_empty_gene_positions(m,base,orth):
    with pytest.raises(ValueError): m.ComputeNDistanceDict(base).within_ortholog_divergence([],orth.copy())

def test_differences(m):
    got=m.differences({'M':np.array([5.,6.]),'R':np.array([]),'X':np.array([1.])},{'M':np.array([2.,4.]),'R':np.array([1.])})
    assert set(got)=={'M'}; np.testing.assert_array_equal(got['M'],[3,2])

def test_fnd(m,tmp_path,monkeypatch):
    fam=tmp_path/'F_dist.pkl'; bg=tmp_path/'bg.pkl'; fam.touch(); bg.touch()
    data={fam:{'M':[5.],'R':[6.],'D':[4.]},bg:{'M':[2.],'R':[4.],'D':[3.]}}
    monkeypatch.setattr(m,'read_pickle',lambda path:data[path])
    # Isolate FND from the separate transform_data helper.
    monkeypatch.setattr(m,'transform_data',lambda d,type_: {k:np.float64(np.mean(v)) for k,v in d.items()})
    out=tmp_path/'fnd.csv'; result=m.calc_FND(fam,bg,data_transform='mean',save_path=out)
    assert result.loc[0,'Group_id']=='F'
    assert result.loc[0,'FND']==pytest.approx(2.)
    assert result.loc[0,'mean Divergence_per_ortholog']=={'M':3.,'R':2.,'D':1.}
    t,p=stats.ttest_1samp([3.,2.,1.],0)
    assert result.loc[0,'1samp_ttest_stat']==pytest.approx(t)
    assert result.loc[0,'1samp_ttest_pvalue']==pytest.approx(p)
    assert pd.read_csv(out).loc[0,'FND']==pytest.approx(2.)
