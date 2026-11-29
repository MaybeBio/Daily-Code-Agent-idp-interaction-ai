import networkx as nx

# Traverses the network to find the tightest spatial arrangement.
def dfs_smallest_angle(graph, start_node=None):
    if not graph.nodes:
        return []

    if start_node is None:
        start_node = sorted(list(graph.nodes))[0]

    visited = set()
    order = []
    stack = [start_node]

    labels = nx.get_node_attributes(graph, 'label')

    while stack:
        node = stack.pop()

        if node not in visited:
            visited.add(node)
            order.append(labels.get(node, str(node)))

            neighbors = []
            for nbr in graph.neighbors(node):
                if nbr not in visited:
                    angle = graph[node][nbr].get('angle', 0.0) 
                    neighbors.append((nbr, angle))

            nbr_sorted = sorted(neighbors, key=lambda x: x[1], reverse=True)

            for nbr, _ in nbr_sorted:
                stack.append(nbr)

    return order

if __name__ == "__main__":
    print("analyzer_traversal.py is working")
