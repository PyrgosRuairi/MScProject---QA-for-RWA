import itertools
import networkx as nx
from time import perf_counter

def classical_solver(G, connection_requests):
    t_start = perf_counter()
    # find 3 shortest paths for each connection request
    connection_paths = []
    for i in range(len(connection_requests)):
        connection = connection_requests[i]
        src, dst = connection[0], connection[1]
        # based on Yen's algorithm
        paths = list(itertools.islice(nx.shortest_simple_paths(G, src, dst), 3)) 
        connection_paths.append({"request": i,
                                "paths": paths,
                                "lengths": [len(p) - 1 for p in paths]})
        
    # print(f"connection paths: {connection_paths}")
        
    # sort the list of connection requests in descending order according to their shortest path
    sorted_connection_paths = sorted(connection_paths, key=lambda x: x["lengths"][0], reverse=True) 

    # print(f"sorted connection paths: {sorted_connection_paths}")

    # assign a wavelength to each connection request
    wavelengths = [] # store a list of edges that use the wavelength
    assignments = [] # store the wavelength and path for each connection
    for k in sorted_connection_paths:
        assigned = False
        for path in k["paths"]:
            path_edges = set((min(u,v), max(u,v)) for u, v in zip(path, path[1:]))
            # try existing wavelengths first
            for i in range(len(wavelengths)):
                if wavelengths[i].isdisjoint(path_edges):
                    wavelengths[i].update(path_edges)
                    assignments.append({"request": k["request"],
                                        "path": path,
                                        "wavelength": i})
                    assigned = True
                    break
            if assigned:
                break
        if not assigned:
            # create new wavelength
            path = k["paths"][0]
            path_edges = set((min(u,v), max(u,v)) for u, v in zip(path, path[1:]))
            wavelengths.append(path_edges)
            assignments.append({"request": k["request"],
                                "path": path,
                                "wavelength": len(wavelengths) - 1})
    
    t_total = perf_counter() - t_start
    # print(f"wavelengths: {wavelengths}")
    print(f"assignments: {assignments}")
            
    # display number of wavelengths used
    # print(f"Number of wavelengths: {len(wavelengths)}")
    # print(f"Time to solution: {t_total}")

    return assignments, len(wavelengths), t_total