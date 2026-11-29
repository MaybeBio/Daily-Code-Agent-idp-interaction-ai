import networkx as nx
import itertools

# Checks if a 4-node cluster forms a complete clique (6 edges).
def is_4_clique(subgraph):
    return subgraph.number_of_edges() == 6

# Checks if a 4-node cluster forms a kite shape (5 edges).
def is_kite(subgraph):
    return subgraph.number_of_edges() == 5

# Scans the whole graph for all 4-clique and kite motifs.
def find_target_subgraphs(graph):
    found_spots = {
        '4-clique': [],
        'kite': []
    }

    labels = nx.get_node_attributes(graph, 'label')

    for nodes_combination in itertools.combinations(graph.nodes(), 4):
        subgraph = graph.subgraph(nodes_combination)

        if not nx.is_connected(subgraph):
            continue

        current_labels = tuple(sorted([labels.get(node, str(node)) for node in nodes_combination]))

        if is_4_clique(subgraph):
            found_spots['4-clique'].append(current_labels)
        elif is_kite(subgraph):
            found_spots['kite'].append(current_labels)

    return found_spots

if __name__ == "__main__":
    print("analyzer_topology.py is working")
