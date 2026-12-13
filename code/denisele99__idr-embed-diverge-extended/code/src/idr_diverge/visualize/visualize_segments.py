import pandas as pd
import numpy as np
import plotly.graph_objects as go
import plotly.express as px

import umap

#Dimensionality reduction using UMAP to visualize segment embeddings as 2D scatterplots or RGB colours 

# ---------------------------------------------------------------------
# The following functions are adapted from:
# https://github.com/bioembeddings/
# Modified by Denise Le
# ---------------------------------------------------------------------

def umap_reduce(embeddings,components=2, **kwargs): #embeddings is a list of embeddings? no labels
    """Wrapper around :meth:`umap.UMAP` with defaults from bio_embeddings
    Adapted from Bioembeddings
    """
    umap_params = dict()

    umap_params['n_components'] = kwargs.get('n_components', components) #modified to get 2 components instead of 3
    umap_params['min_dist'] = kwargs.get('min_dist', .6)
    umap_params['spread'] = kwargs.get('spread', 1)
    umap_params['random_state'] = kwargs.get('random_state', 420)
    umap_params['n_neighbors'] = kwargs.get('n_neighbors', 15)
    umap_params['verbose'] = kwargs.get('verbose', 1)
    umap_params['metric'] = kwargs.get('metric', 'cosine')

    transformed_embeddings = umap.UMAP(**umap_params).fit_transform(embeddings) # umap.umap_.UMAP(**umap_params).fit_transform(embeddings)

    return transformed_embeddings


def umap_model(embeddings, **kwargs):
    ''' saves umap model trained on embeddings. use umap_model.transform(new_data) to get transformations on new data'''
    umap_params = dict()

    umap_params['n_components'] = kwargs.get('n_components', 3) 
    umap_params['min_dist'] = kwargs.get('min_dist', .6)
    umap_params['spread'] = kwargs.get('spread', 1)
    umap_params['random_state'] = kwargs.get('random_state', 420)
    umap_params['n_neighbors'] = kwargs.get('n_neighbors', 15)
    umap_params['verbose'] = kwargs.get('verbose', 1)
    umap_params['metric'] = kwargs.get('metric', 'cosine')


    umap_model = umap.umap_.UMAP(**umap_params).fit(embeddings)

    return umap_model


# ---------------------------------------------------------------------
# The following functions are implemented from:
# Sangster et al. (2025) "Zero-shot segmentation using embeddings from a protein language model identifies functional regions in the human proteome", 
#  https://github.com/moses-lab/zero-shot-protein-segmentation
# ---------------------------------------------------------------------

def sigmoid_RGB_converter(z):
    z = sigmoid_converter(z)
    return [("0"+hex(int(255*x))[2:])[-2:] for x in z]

def sigmoid_converter(z):
    z = z - np.mean(z)
    return 1/(1 + np.exp(-z))


def umap_to_rgb_sigmoid(data):
    red = sigmoid_RGB_converter(data["X"])
    green = sigmoid_RGB_converter(data["Y"])
    blue = sigmoid_RGB_converter(data["Z"])

    rgb = ["#"+red[ii]+green[ii]+blue[ii] for ii in range(len(red))]

    return rgb

def normalizer_converter(z):
    z = z - np.mean(z)
    z = z + np.abs(np.min(z))
    return z/np.max(z)


def RGB_converter(z):
    z = normalizer_converter(z)
    return [("0"+hex(int(x*255))[2:])[-2:] for x in z]

def umap_to_rgb(data):
    red = RGB_converter(data["X"])
    green = RGB_converter(data["Y"])
    blue = RGB_converter(data["Z"])

    rgb = ["#"+red[ii]+green[ii]+blue[ii] for ii in range(len(red))]

    return rgb



#Additional plotting functions

def get_rgb_embeddings(embed_df:pd.DataFrame,segment_label:bool = True):
    embed_keys = embed_df.iloc[:,0]
    embeddings = embed_df.iloc[:,1:].to_numpy()#df_concat.iloc[:,1:].to_numpy()
    umap_embed = umap_reduce(embeddings,3)

    data = pd.DataFrame(umap_embed,columns=['X','Y','Z'])

    data['KEY']=list(embed_keys)
    data['ID'] = data['KEY'].apply(lambda x: x.split('_')[0])
    data['POS'] = data['KEY'].apply(lambda x: [int(p) for p in x.split('_')[-2:]])

    data["RGB"] = umap_to_rgb_sigmoid(data)
    
    if segment_label:
        data['LABEL']= data['KEY'].apply(lambda x: 'IDR' if 'IDR' in x else 'DOMAIN')

    return data

