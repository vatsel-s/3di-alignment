from bisect import bisect_left

# SISY names end in their chains (1fr3KL -> KL), RIPC names hold one chain (d1ay9b_ -> B)
def chains_from_name(name):
    if(name.startswith('d')):
        return name[5].upper()
    return name[4:]

# " 117 :E:A" -> ('A', 117, '')   and   "  52A:G:B" -> ('B', 52, 'A')
def parse_residue(text):
    parts = text.split(':')
    num = parts[0].strip()
    chain = parts[2].strip()
    icode = ''
    if(num[-1].isalpha()):
        icode = num[-1]
        num = num[:-1]
    return (chain, int(num), icode)

# each reference alignment is a set of (residue1, residue2) pairs, some files have alternatives
def load_reference(xml_path):
    alternatives = []
    for line in open(xml_path):
        line = line.strip()
        if(line.startswith('<alternative')):
            alternatives.append(set())
        elif(line.startswith('<row>')):
            cells = line.replace('<row><meq>', '').replace('</meq></row>', '').split('</meq><meq>')
            alternatives[-1].add((parse_residue(cells[0]), parse_residue(cells[1])))
    return alternatives

# (residue1, residue2) ids for every aligned position where neither side is a gap
def aligned_pairs(path, ids1, ids2):
    pairs = set()
    for i, j in path:
        if(i is not None and j is not None):
            pairs.add((ids1[i], ids2[j]))
    return pairs

# % of the reference pairs our alignment also made, best over alternative references
def qc(pairs, alternatives):
    best = 0
    for reference in alternatives:
        score = 100 * len(pairs & reference) / len(reference)
        best = max(best, score)
    return best

# highest Qc an alignment that keeps residue order could reach, circular also allows cutting protein 2 once and rejoining it
def best_possible_qc(alternatives, ids1, ids2, circular):
    best = 0
    for reference in alternatives:
        positions = []
        for residue1, residue2 in reference:
            positions.append((ids1.index(residue1), ids2.index(residue2)))
        positions.sort()
        cuts = [0]
        if(circular):
            cuts = []
            for i, j in positions:
                cuts.append(j)
        for cut in cuts:
            # longest chain of reference pairs that moves forward in both proteins (longest increasing subsequence)
            tails = []
            for i, j in positions:
                j = (j - cut) % len(ids2)
                k = bisect_left(tails, j)
                if(k == len(tails)):
                    tails.append(j)
                else:
                    tails[k] = j
            best = max(best, 100 * len(tails) / len(reference))
    return best
