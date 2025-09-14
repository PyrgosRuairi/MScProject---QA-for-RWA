import re

def problem_size_parameters(G, connections):
    K = len(connections)
    E = len(G.edges())
    V = len(G.nodes())

    return K, E, V

def problem_variables(L, K, E): # could use classes to represent variable objects which refer to variable reference
    Ls = [f"l{l}" for l in range(L)]
    Ks = [f"k{k}" for k in range(K)]
    Es = [f"e{e}" for e in range(E)]

    return Ls, Ks, Es

# Custom Ordering for Variables
def variable_sort_key(var):
    if not isinstance(var, str):
        return (999,)
    # lx
    match = re.fullmatch(r"l(\d+)", var)
    if match:
        return (0, int(match.group(1)))
    # kx
    match = re.fullmatch(r"k(\d+)", var)
    if match:
        return (1, int(match.group(1)))
    # lxky
    match = re.fullmatch(r"l(\d+)k(\d+)", var)
    if match:
        return (2, int(match.group(1)), int(match.group(2)))
    # lxkyez
    match = re.fullmatch(r"l(\d+)k(\d+)e(\d+)", var)
    if match:
        return (3, int(match.group(1)), int(match.group(2)), int(match.group(3)))
    # sxC4_lyez
    match = re.fullmatch(r"s(\d+)c4_l(\d+)e(\d+)", var)
    if match:
        return (4, int(match.group(1)), int(match.group(2)), int(match.group(3)))
    # sxC6_lykz
    match = re.fullmatch(r"s(\d+)c6_l(\d+)k(\d+)", var)
    if match:
        return (5, int(match.group(1)), int(match.group(2)), int(match.group(3)))
    # sxC7_lykzew
    match = re.fullmatch(r"s(\d+)c7_l(\d+)k(\d+)e(\d+)", var)
    if match:
        return (6, int(match.group(1)), int(match.group(2)), int(match.group(3)), int(match.group(4)))
    # fallback: place unknowns at end
    return (999, var)

# Binary Quadratic Expansion
def expand_binary_quadratic(expansion, p, func):
    for term1 in func:
        for term2 in func:
            if term1[0] == 1 and term2[0] == 1: # constant terms
                expansion[(1, 1)] = expansion.get((1, 1), 0) + p*term1[1]*term2[1]
            elif term1[0] == 1:
                expansion[(term2[0], term2[0])] = expansion.get((term2[0], term2[0]), 0) + p*term1[1]*term2[1]
            elif term2[0] == 1:
                expansion[(term1[0], term1[0])] = expansion.get((term1[0], term1[0]), 0) + p*term1[1]*term2[1]
            else:
                l_term, h_term = sorted([term1[0], term2[0]], key=variable_sort_key)
                expansion[(l_term, h_term)] = expansion.get((l_term, h_term), 0) + p * term1[1] * term2[1]
            
    return expansion

# OF/Condition Generators
def generate_QUBO_OF(qubo, Ls):
    for l in Ls:
        qubo[(l, l)] = qubo.get((l, l), 0) + 1
    return qubo

# def generate_QUBO_C1(qubo, p, k): # for all k
#     qubo = expand_binary_quadratic(qubo, p, [(k, 1), (1, -1)])
#     return qubo

# def generate_QUBO_C2(qubo, p, l, lk): # for all l, k
#     qubo[(lk, lk)] = qubo.get((lk, lk), 0) + p
#     qubo[(l, lk)] = qubo.get((l, lk), 0) - p  
#     return qubo

def generate_QUBO_C3(qubo, p, k, Ls): # for all k
    LKs = [f"{l}{k}" for l in Ls]
    func = [(lk, 1) for lk in LKs]
    func.append((1, -1))
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C4(qubo, p, l, e, Ks): # for all l, e
    LKEs = [f"{l}{k}{e}" for k in Ks]
    func = [(lke, 1) for lke in LKEs]
    func.extend([(l, -1), (f"s0c4_{l}{e}", 1)])
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C5(qubo, p, l, k, Es): # for all l, k, v in s,d
    # edges adjacent to source/destination nodes
    LKEs = [f"{l}{k}{e}" for e in Es]
    func = [(lke, 1) for lke in LKEs]
    func.append((f"{l}{k}", -1))
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C6(qubo, p, l, k, v, Es): # for all l, k, v not in s,d
    # edges adjacent to internal nodes
    LKEs = [f"{l}{k}{e}" for e in Es]
    func = [(lke, 1) for lke in LKEs]
    func.extend([(f"{l}{k}", -2), (f"s0c6_{l}{k}{v}", 1), (f"s1c6_{l}{k}{v}", 2)])
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C7(qubo, p, l, k, v, e, _Es): # for all l, k, e in w(v), v not in s,d
    # edges adjacent to nodes with e adjacent (e not in Es)
    LK_Es = [f"{l}{k}{_e}" for _e in _Es]
    func = [(lk_e, 1) for lk_e in LK_Es]
    func.extend([(f"{l}{k}{e}", -1), (f"s0c7_{l}{k}{v}{e}", -1), (f"s1c7_{l}{k}{v}{e}", -2)])
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def get_edge_label(G, edge):
    if edge[0] < edge[1]:
        e = list(G.edges()).index(edge)
    else:
        edge = (edge[1], edge[0])
        e = list(G.edges()).index(edge)
    return f"e{e}"

def get_edges(G, n):
    edges = G.edges(n)
    es = []
    for edge in edges:
        if edge[0] < edge[1]:
            e = list(G.edges()).index(edge)
        else:
            edge = (edge[1], edge[0])
            e = list(G.edges()).index(edge)
        es.append(f"e{e}")
    return es

def get_other_edges(G, n, e):
    edges = G.edges(n)
    _es = []
    for edge in edges:
        if edge != e:
            if edge[0] < edge[1]:
                _e = list(G.edges()).index(edge)
            else:
                edge = (edge[1], edge[0])
                _e = list(G.edges()).index(edge)
            _es.append(f"e{_e}")
    return _es

# Q-matrix in upper triangular form
def create_edge_q_hash_map(G, connection_requests, L, p):  
    K, E, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Es = problem_variables(L, K, E)

    condition_count = 0

    # Build Q
    q = {}
    # OF
    q = generate_QUBO_OF({}, Ls)
    # C1
    # for k in Ks:
    #     q = generate_QUBO_C1(q, p, k)
    # C2
    # for l in Ls:
    #     for k in Ks:
    #         lk = f"{l}{k}"
    #         q = generate_QUBO_C2(q, p, l, lk)
    # C3
    for k in Ks:
        q = generate_QUBO_C3(q, p, k, Ls)
        condition_count += 1
    # C4
    for l in Ls:
        for e in Es:
            q = generate_QUBO_C4(q, p, l, e, Ks)
            condition_count += 1
    # C5
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in sd_nodes:
                es = get_edges(G, n)
                q = generate_QUBO_C5(q, p, l, k, es)
                condition_count += 1
    # C6
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd_nodes and G.degree(n) >= 2: # iterate over internal nodes
                    es = get_edges(G, n)
                    q = generate_QUBO_C6(q, p, l, k, f"v{n}", es)
                    condition_count += 1
    # C7
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd_nodes and G.degree(n) >= 2: # iterate over internal nodes
                    for edge in G.edges(n):
                        e = get_edge_label(G, edge)
                        _es = get_other_edges(G, n, edge)
                        q = generate_QUBO_C7(q, p, l, k, f"v{n}", e, _es) 
                        condition_count += 1

    c = q.pop((1, 1), 0)

    return q, c, condition_count

# Validity checker for solutions
def check_edge_solution_validity(G, connection_requests, L, sample):
    K, E, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Es = problem_variables(L, K, E)

    # C1
    # for k in Ks:
    #     if sample.sample[k] != 1:
    #         return False, ("C1", k)
    
    # C2
    # for l in Ls:
    #     for k in Ks:
    #         if sample.sample[l] < sample.sample[f"{l}{k}"]:
    #             return False, ("C2", [l, k])
            
    # C3
    for k in Ks:
        lk_sum = 0
        for l in Ls:
            lk_sum += sample.sample[f"{l}{k}"]
        if lk_sum != 1:
            return False, ("C3", [k])
        
    # C4
    for l in Ls:
        for e in Es:
            lke_sum = 0
            for k in Ks:
                lke_sum += sample.sample[f"{l}{k}{e}"]
            if lke_sum > sample.sample[f"{l}"]:
                return False, ("C4", [l, e])
            
    # C5
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in sd_nodes:
                es = get_edges(G, n)
                lke_sum = 0
                for e in es:
                    lke_sum += sample.sample[f"{l}{k}{e}"]
                if lke_sum != sample.sample[f"{l}{k}"]:
                    return False, ("C5", [l, k, n])
                
    # C6
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd_nodes: # iterate over internal nodes
                    es = get_edges(G, n)
                    lke_sum = 0
                    for e in es:
                        lke_sum += sample.sample[f"{l}{k}{e}"]
                    if lke_sum > 2*sample.sample[f"{l}{k}"]:
                        return False,  ("C6", [l, k, f"v{n}"])
                    
    # C7
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd_nodes: # iterate over internal nodes
                    for edge in G.edges(n):
                        e = get_edge_label(G, edge)
                        _es = get_other_edges(G, n, edge)
                        lk_e_sum = 0
                        for _e in _es:
                            lk_e_sum += sample.sample[f"{l}{k}{_e}"]
                        if lk_e_sum < sample.sample[f"{l}{k}{e}"]:
                            return False,  ("C7", [l, k, f"v{n}", e], [int(lk_e_sum), int(sample.sample[f"{l}{k}{e}"])])
    
    return True, ()

# Validity checker for solutions
def check_edge_solution_validity_F_ANALYSIS(G, connection_requests, L, sample):
    K, E, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Es = problem_variables(L, K, E)

    failures = []

    # C1
    # for k in Ks:
    #     if sample.sample[k] != 1:
    #         return False, ("C1", k)
    
    # C2
    # for l in Ls:
    #     for k in Ks:
    #         if sample.sample[l] < sample.sample[f"{l}{k}"]:
    #             return False, ("C2", [l, k])
            
    # C3
    for k in Ks:
        lk_sum = 0
        for l in Ls:
            lk_sum += sample.sample[f"{l}{k}"]
        if lk_sum != 1:
            failures.append("C1")
            break
        
    # C4
    for l in Ls:
        for e in Es:
            lke_sum = 0
            for k in Ks:
                lke_sum += sample.sample[f"{l}{k}{e}"]
            if lke_sum > sample.sample[f"{l}"]:
                failures.append("C2")
                break
        if "C2" in failures:
            break
            
    # C5
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in sd_nodes:
                es = get_edges(G, n)
                lke_sum = 0
                for e in es:
                    lke_sum += sample.sample[f"{l}{k}{e}"]
                if lke_sum != sample.sample[f"{l}{k}"]:
                    failures.append("C3")
                    break
            if "C3" in failures:
                break
        if "C3" in failures:
            break
                
    # C6
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd_nodes: # iterate over internal nodes
                    es = get_edges(G, n)
                    lke_sum = 0
                    for e in es:
                        lke_sum += sample.sample[f"{l}{k}{e}"]
                    if lke_sum > 2*sample.sample[f"{l}{k}"]:
                        failures.append("C4")
                        break
            if "C4" in failures:
                break
        if "C4" in failures:
            break
                    
    # C7
    for l in Ls:
        for k in Ks:
            sd_nodes = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd_nodes: # iterate over internal nodes
                    for edge in G.edges(n):
                        e = get_edge_label(G, edge)
                        _es = get_other_edges(G, n, edge)
                        lk_e_sum = 0
                        for _e in _es:
                            lk_e_sum += sample.sample[f"{l}{k}{_e}"]
                        if lk_e_sum < sample.sample[f"{l}{k}{e}"]:
                            failures.append("C5")
                            break
                if "C5" in failures:
                    break
            if "C5" in failures:
                break
        if "C5" in failures:
            break
    
    return failures