import networkx as nx

# Measures the network traffic bottleneck scores for all nodes.
def calculate_betweenness(graph):

    if not graph.nodes:
        return {}

    bc_raw = nx.betweenness_centrality(graph, normalized=True)

    labels = nx.get_node_attributes(graph, 'label')
    bc_labeled = {labels[node]: score for node, score in bc_raw.items()}

    return bc_labeled

if __name__ == "__main__":
    print("analyzer_centrality.py is working")
