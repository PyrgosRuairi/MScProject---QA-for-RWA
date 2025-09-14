import re

def problem_size_parameters(G, connections):
    K = len(connections)
    A = len(G.edges())
    V = len(G.nodes())

    return K, A, V

def problem_variables(L, K, A): # could use classes to represent variable objects which refer to variable reference
    Ls = [f"l{l}" for l in range(L)]
    Ks = [f"k{k}" for k in range(K)]
    Aos = [f"a{a}+" for a in range(A)]
    Ais = [f"a{a}-" for a in range(A)]

    return Ls, Ks, Aos, Ais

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
# Generates an symmetric matrix

# binary variable ^ 2 = binary variable ^ 1

def generate_QUBO_OF(qubo, Ls):
    for l in Ls:
        qubo[(l, l)] = qubo.get((l, l), 0) + 1
    return qubo

# def generate_QUBO_C1(qubo, p, k): # for all k
#     qubo = expand_binary_quadratic(qubo, p, [(k, 1), (1, -1)])
#     return qubo

def generate_QUBO_C2(qubo, p, l, lk): # for all l, k
    qubo[(lk, lk)] = qubo.get((lk, lk), 0) + p
    qubo[(l, lk)] = qubo.get((l, lk), 0) - p  
    return qubo

def generate_QUBO_C3(qubo, p, k, Ls): # for all k
    LKs = [f"{l}{k}" for l in Ls]
    func = [(lk, 1) for lk in LKs]
    func.append((1, -1))
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C4_0(qubo, p, l, ao, ai, Ks): # for all l, e
    LKAos = [f"{l}{k}{ao}" for k in Ks]
    LKAis = [f"{l}{k}{ai}" for k in Ks]
    for lka in LKAos+LKAis:
        qubo[(lka, lka)] = qubo.get((lka, lka), 0) + p    
        qubo[(l, lka)] = qubo.get((l, lka), 0) - p
    return qubo

def generate_QUBO_C4_1(qubo, p, l, ao, ai, Ks): # for all l, e
    LKAs = [f"{l}{k}{a}" for k in Ks for a in [ao, ai]]
    for i in range(len(LKAs)):
        for j in range(i+1, len(LKAs)):
            l_term, h_term = sorted([LKAs[i], LKAs[j]], key=variable_sort_key)
            qubo[l_term, h_term] = qubo.get((l_term, h_term), 0) + p
    return qubo

def generate_QUBO_C4(qubo, p, l, ao, ai, Ks):
    LKAos = [f"{l}{k}{ao}" for k in Ks]
    LKAis = [f"{l}{k}{ai}" for k in Ks]
    func = [(lka, 1) for lka in LKAos+LKAis]
    func.extend([(l, -1), (f"s{l}{ao[:-1]}", 1)])
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C5(qubo, p, l, k, Aos, Ais): # for all l, k, v source
    # arcs adjacent to source nodes
    LKAos = [f"{l}{k}{a}" for a in Aos]
    LKAis = [f"{l}{k}{a}" for a in Ais]
    func = [(lka, 1) for lka in LKAos]
    func.extend([(lka, -1) for lka in LKAis])
    func.append((f"{l}{k}", -1))
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C6(qubo, p, l, k, Aos, Ais): # for all l, k, v destination
    # arcs adjacent to destination nodes
    LKAos = [f"{l}{k}{a}" for a in Aos]
    LKAis = [f"{l}{k}{a}" for a in Ais]
    func = [(lka, 1) for lka in LKAos]
    func.extend([(lka, -1) for lka in LKAis])
    func.append((f"{l}{k}", 1))
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def generate_QUBO_C7(qubo, p, l, k, Aos, Ais): # for all l, k, v internal
    LKAos = [f"{l}{k}{a}" for a in Aos]
    LKAis = [f"{l}{k}{a}" for a in Ais]
    func = [(lka, 1) for lka in LKAos]
    func.extend([(lka, -1) for lka in LKAis])
    qubo = expand_binary_quadratic(qubo, p, func)
    return qubo

def get_arcs(G, n):
    edge_index = {tuple(sorted(e)): i for i, e in enumerate(G.edges())}
    aos, ais = [], []
    for u, v in G.edges(n):
        e_sorted = (u, v) if u < v else (v, u)
        a = edge_index[e_sorted]
        low, high = e_sorted
        if n == low:
            aos.append(f"a{a}+")
            ais.append(f"a{a}-")
        else:
            aos.append(f"a{a}-")
            ais.append(f"a{a}+")
    return aos, ais

# Q-matrix in symmetric form
# Remove the constants and store in c

def create_arc_q_hash_map_no_slack(G, connection_requests, L, p):  
    K, A, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Aos, Ais = problem_variables(L, K, A)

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
    # C4_0
    for l in Ls:
        for ao, ai in zip(Aos, Ais):
            q = generate_QUBO_C4_0(q, p, l, ao, ai, Ks)
            condition_count += 1
    # C4_1
    for l in Ls:
        for ao, ai in zip(Aos, Ais):
            q = generate_QUBO_C4_1(q, p, l, ao, ai, Ks)
            condition_count += 1
    # C5
    for l in Ls:
        for k in Ks:
            s = connection_requests[int(k[1:])][0] # get source nodes for each k
            aos, ais = get_arcs(G, s)
            q = generate_QUBO_C5(q, p, l, k, aos, ais)
            condition_count += 1
    # C6
    for l in Ls:
        for k in Ks:
            d = connection_requests[int(k[1:])][1] # get destination nodes for each k
            aos, ais = get_arcs(G, d)
            q = generate_QUBO_C6(q, p, l, k, aos, ais)
            condition_count += 1
    # C7
    for l in Ls:
        for k in Ks:
            sd = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd and G.degree(n) >= 2: # iterate over internal nodes
                    aos, ais = get_arcs(G, n)
                    q = generate_QUBO_C7(q, p, l, k, aos, ais) 
                    condition_count += 1

    c = q.pop((1, 1), 0)

    return q, c, condition_count

# Q-matrix in symmetric form
# Remove the constants and store in c

def create_arc_q_hash_map_slack(G, connection_requests, L, p):  
    K, A, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Aos, Ais = problem_variables(L, K, A)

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
        for ao, ai in zip(Aos, Ais):
            q = generate_QUBO_C4(q, p, l, ao, ai, Ks)
            condition_count += 1
    # C5
    for l in Ls:
        for k in Ks:
            s = connection_requests[int(k[1:])][0] # get source nodes for each k
            aos, ais = get_arcs(G, s)
            q = generate_QUBO_C5(q, p, l, k, aos, ais)
            condition_count += 1
    # C6
    for l in Ls:
        for k in Ks:
            d = connection_requests[int(k[1:])][1] # get destination nodes for each k
            aos, ais = get_arcs(G, d)
            q = generate_QUBO_C6(q, p, l, k, aos, ais)
            condition_count += 1
    # C7
    for l in Ls:
        for k in Ks:
            sd = connection_requests[int(k[1:])] # get source/destination nodes for each k
            for n in G.nodes:
                if n not in sd and G.degree(n) >= 2: # iterate over internal nodes
                    aos, ais = get_arcs(G, n)
                    q = generate_QUBO_C7(q, p, l, k, aos, ais) 
                    condition_count += 1

    c = q.pop((1, 1), 0)

    return q, c, condition_count

# Validity checker for solutions
def check_arc_solution_validity_no_slack(G, connection_requests, L, sample):
    K, A, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Aos, Ais = problem_variables(L, K, A)

    # C1
    # for k in Ks:
    #     if sample.sample[k] != 1:
    #         return False, ("C1", k)
    
    # C2
    for l in Ls:
        for k in Ks:
            if sample.sample[l] < sample.sample[f"{l}{k}"]:
                return False, ("C2", [l, k])
            
    # C3
    for k in Ks:
        lk_sum = 0
        for l in Ls:
            lk_sum += sample.sample[f"{l}{k}"]
        if lk_sum != 1:
            return False, ("C3", [k])
        
    # C4_0
    for l in Ls:
        if sample.sample[f"{l}"] == 0:
            for ao, ai in zip(Aos, Ais):
                lka_sum = 0
                for k in Ks:
                    lka_sum += sample.sample[f"{l}{k}{ao}"] + sample.sample[f"{l}{k}{ai}"]
                if lka_sum != 0:
                    return False, ("C4_0", [l, ao, ai])
            
    # C4_1
    for l in Ls:
        if sample.sample[f"{l}"] == 1:
            for ao, ai in zip(Aos, Ais):
                LKAs = [f"{l}{k}{a}" for k in Ks for a in [ao, ai]]
                for i in range(len(LKAs)):
                    for j in range(i+1, len(LKAs)):
                        if sample.sample[LKAs[i]] and sample.sample[LKAs[j]]:
                            return False, ("C4_1", [l, LKAs[i], LKAs[j]])

    # C5
    for l in Ls:
        for k in Ks:
            s = connection_requests[int(k[1:])][0] # get source nodes for each k
            aos, ais = get_arcs(G, s)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != sample.sample[f"{l}{k}"]:
                return False, ("C5", [l, k, s])
                
    # C6
    for l in Ls:
        for k in Ks:
            d = connection_requests[int(k[1:])][1] # get source nodes for each k
            aos, ais = get_arcs(G, d)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != -sample.sample[f"{l}{k}"]:
                return False, ("C6", [l, k, d])
                    
    # C7
    for l in Ls:
        for k in Ks:
            sd = connection_requests[int(k[1:])] # get source nodes for each k
            for n in G.nodes:
                if n not in sd and G.degree(n) >= 2: # iterate over internal nodes
                    aos, ais = get_arcs(G, n)
                    lka_sum = 0
                    for ao in aos:
                        lka_sum += sample.sample[f"{l}{k}{ao}"]
                    for ai in ais:
                        lka_sum -= sample.sample[f"{l}{k}{ai}"]
                    if lka_sum != 0:
                        return False,  ("C7", [l, k, n])
    
    return True, ()

def check_arc_solution_validity_no_slack_F_ANALYSIS(G, connection_requests, L, sample):
    K, A, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Aos, Ais = problem_variables(L, K, A)

    failures = []
    # C1
    # for k in Ks:
    #     if sample.sample[k] != 1:
    #         return False, ("C1", k)
    
    # # C2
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
        
    # C4_0
    for l in Ls:
        if sample.sample[f"{l}"] == 0:
            for ao, ai in zip(Aos, Ais):
                lka_sum = 0
                for k in Ks:
                    lka_sum += sample.sample[f"{l}{k}{ao}"] + sample.sample[f"{l}{k}{ai}"]
                if lka_sum != 0:
                    failures.append("C2_0")
                    break
            if "C2_0" in failures:
                break            
            
    # C4_1
    for l in Ls:
        if sample.sample[f"{l}"] == 1:
            for ao, ai in zip(Aos, Ais):
                LKAs = [f"{l}{k}{a}" for k in Ks for a in [ao, ai]]
                for i in range(len(LKAs)):
                    for j in range(i+1, len(LKAs)):
                        if sample.sample[LKAs[i]] and sample.sample[LKAs[j]]:
                            failures.append("C2_1")
                            break
                    if "C2_1" in failures:
                        break      
                if "C2_1" in failures:
                    break  
            if "C2_1" in failures:
                break  

    # C5
    for l in Ls:
        for k in Ks:
            s = connection_requests[int(k[1:])][0] # get source nodes for each k
            aos, ais = get_arcs(G, s)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != sample.sample[f"{l}{k}"]:
                failures.append("C3")
                break
        if "C3" in failures:
            break
                
    # C6
    for l in Ls:
        for k in Ks:
            d = connection_requests[int(k[1:])][1] # get source nodes for each k
            aos, ais = get_arcs(G, d)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != -sample.sample[f"{l}{k}"]:
                failures.append("C4")
                break
        if "C4" in failures:
            break
                    
    # C7
    for l in Ls:
        for k in Ks:
            sd = connection_requests[int(k[1:])] # get source nodes for each k
            for n in G.nodes:
                if n not in sd and G.degree(n) >= 2: # iterate over internal nodes
                    aos, ais = get_arcs(G, n)
                    lka_sum = 0
                    for ao in aos:
                        lka_sum += sample.sample[f"{l}{k}{ao}"]
                    for ai in ais:
                        lka_sum -= sample.sample[f"{l}{k}{ai}"]
                    if lka_sum != 0:
                        failures.append("C5")
                        break
            if "C5" in failures:
                break
        if "C5" in failures:
            break
    
    return failures

def check_arc_solution_validity_slack(G, connection_requests, L, sample):
    K, A, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Aos, Ais = problem_variables(L, K, A)

    # C1
    # for k in Ks:
    #     if sample.sample[k] != 1:
    #         return False, ("C1", k)
    
    # C2
    for l in Ls:
        for k in Ks:
            if sample.sample[l] < sample.sample[f"{l}{k}"]:
                return False, ("C2", [l, k])
            
    # C3
    for k in Ks:
        lk_sum = 0
        for l in Ls:
            lk_sum += sample.sample[f"{l}{k}"]
        if lk_sum != 1:
            return False, ("C3", [k])
        
    # C4
    for l in Ls:
        for ao, ai in zip(Aos, Ais):
            lka_sum = 0
            for k in Ks:
                lka_sum += sample.sample[f"{l}{k}{ao}"] + sample.sample[f"{l}{k}{ai}"]
            if lka_sum > sample.sample[f"{l}"]:
                return False, ("C4", [l, ao, ai])

    # C5
    for l in Ls:
        for k in Ks:
            s = connection_requests[int(k[1:])][0] # get source nodes for each k
            aos, ais = get_arcs(G, s)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != sample.sample[f"{l}{k}"]:
                return False, ("C5", [l, k, s])
                
    # C6
    for l in Ls:
        for k in Ks:
            d = connection_requests[int(k[1:])][1] # get source nodes for each k
            aos, ais = get_arcs(G, d)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != -sample.sample[f"{l}{k}"]:
                return False, ("C6", [l, k, d])
                    
    # C7
    for l in Ls:
        for k in Ks:
            sd = connection_requests[int(k[1:])] # get source nodes for each k
            for n in G.nodes:
                if n not in sd and G.degree(n) >= 2: # iterate over internal nodes
                    aos, ais = get_arcs(G, n)
                    lka_sum = 0
                    for ao in aos:
                        lka_sum += sample.sample[f"{l}{k}{ao}"]
                    for ai in ais:
                        lka_sum -= sample.sample[f"{l}{k}{ai}"]
                    if lka_sum != 0:
                        return False,  ("C7", [l, k, n])
    
    return True, ()

def check_arc_solution_validity_slack_F_ANALYSIS(G, connection_requests, L, sample):
    K, A, V = problem_size_parameters(G, connection_requests)
    Ls, Ks, Aos, Ais = problem_variables(L, K, A)

    failures = []
    # C1
    # for k in Ks:
    #     if sample.sample[k] != 1:
    #         return False, ("C1", k)
    
    # # C2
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
        for ao, ai in zip(Aos, Ais):
            lka_sum = 0
            for k in Ks:
                lka_sum += sample.sample[f"{l}{k}{ao}"] + sample.sample[f"{l}{k}{ai}"]
            if lka_sum > sample.sample[f"{l}"]:
                failures.append("C2")
                break
        if "C2" in failures:
            break

    # C5
    for l in Ls:
        for k in Ks:
            s = connection_requests[int(k[1:])][0] # get source nodes for each k
            aos, ais = get_arcs(G, s)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != sample.sample[f"{l}{k}"]:
                failures.append("C3")
                break
        if "C3" in failures:
            break
                
    # C6
    for l in Ls:
        for k in Ks:
            d = connection_requests[int(k[1:])][1] # get source nodes for each k
            aos, ais = get_arcs(G, d)
            lka_sum = 0
            for ao in aos:
                lka_sum += sample.sample[f"{l}{k}{ao}"]
            for ai in ais:
                lka_sum -= sample.sample[f"{l}{k}{ai}"]
            if lka_sum != -sample.sample[f"{l}{k}"]:
                failures.append("C4")
                break
        if "C4" in failures:
            break
                    
    # C7
    for l in Ls:
        for k in Ks:
            sd = connection_requests[int(k[1:])] # get source nodes for each k
            for n in G.nodes:
                if n not in sd and G.degree(n) >= 2: # iterate over internal nodes
                    aos, ais = get_arcs(G, n)
                    lka_sum = 0
                    for ao in aos:
                        lka_sum += sample.sample[f"{l}{k}{ao}"]
                    for ai in ais:
                        lka_sum -= sample.sample[f"{l}{k}{ai}"]
                    if lka_sum != 0:
                        failures.append("C5")
                        break
            if "C5" in failures:
                break
        if "C5" in failures:
            break
    
    return failures