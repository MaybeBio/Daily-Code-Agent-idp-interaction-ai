import networkx as nx
import numpy as np

# Connects residues that are physically close (under threshold) to form a graph.
def build_graph(centroids_df, threshold=8.0):

    graph = nx.Graph()

    for _, row in centroids_df.iterrows():
        resid = int(row['resid'])
        graph.add_node(
            resid, 
            label=f"{row['resname']}-{resid}",
            pos=np.array([row['x'], row['y'], row['z']])
        )

    nodes = list(graph.nodes)
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            n1, n2 = nodes[i], nodes[j]

            pos1 = graph.nodes[n1]['pos']
            pos2 = graph.nodes[n2]['pos']

            dist = np.linalg.norm(pos1 - pos2)

            if dist <= threshold:
                dot = np.dot(pos1, pos2)
                norm1 = np.linalg.norm(pos1)
                norm2 = np.linalg.norm(pos2)

                if norm1 == 0 or norm2 == 0:
                    angle_deg = 0.0
                else:
                    cos_theta = np.clip(dot / (norm1 * norm2), -1.0, 1.0)
                    angle_deg = np.degrees(np.arccos(cos_theta))

                graph.add_edge(n1, n2, weight=dist, angle=round(angle_deg, 3))

    return graph

if __name__ == "__main__":
    print("graph_builder.py is working")
