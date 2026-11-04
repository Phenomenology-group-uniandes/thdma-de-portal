"""Minimal SLHA reader / DECAY-block editor (no external dependencies)."""
import re


def read_blocks(text):
    """Return {BLOCKNAME: {key_tuple: value}} for all non-DECAY blocks."""
    blocks, cur = {}, None
    for line in text.splitlines():
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        up = s.upper()
        if up.startswith("BLOCK"):
            cur = s.split()[1].upper()
            blocks[cur] = {}
            continue
        if up.startswith("DECAY"):
            cur = None
            continue
        if cur is None:
            continue
        tok = s.split()
        try:
            keys = tuple(int(t) for t in tok[:-1])
            blocks[cur][keys] = float(tok[-1])
        except ValueError:
            pass
    return blocks


def read_decays(text):
    """Return {pdg: (width, [(br, [daughters]), ...])}."""
    decays, cur = {}, None
    for line in text.splitlines():
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        tok = s.split()
        if tok[0].upper() == "DECAY":
            cur = int(tok[1])
            decays[cur] = (float(tok[2]), [])
        elif tok[0].upper() == "BLOCK":
            cur = None
        elif cur is not None:
            nda = int(tok[1])
            decays[cur][1].append((float(tok[0]), [int(t) for t in tok[2:2 + nda]]))
    return decays


_DECAY_RE = re.compile(r"^DECAY\s+(-?\d+)", re.I)


def add_channel(text, pdg, width_new, daughters, comment):
    """Add an extra channel with partial width `width_new` to DECAY `pdg`,
    rescaling the existing branching ratios and the total width."""
    lines = text.splitlines()
    out, i = [], 0
    while i < len(lines):
        m = _DECAY_RE.match(lines[i].strip())
        if not (m and int(m.group(1)) == pdg):
            out.append(lines[i])
            i += 1
            continue
        tok = lines[i].split()
        gold = float(tok[2])
        gnew = gold + width_new
        f = gold / gnew if gnew > 0 else 0.0
        out.append(f"DECAY {pdg:>10d} {gnew:16.8E}   # total width (incl. DE channel)")
        i += 1
        while i < len(lines):
            s = lines[i].strip()
            if not s or s.startswith("#"):
                out.append(lines[i]); i += 1; continue
            tk = s.split()
            if tk[0].upper() in ("DECAY", "BLOCK"):
                break
            com = lines[i].split("#", 1)[1] if "#" in lines[i] else ""
            nda = int(tk[1])
            out.append(f"   {float(tk[0]) * f:16.8E}    {nda}  " + "  ".join(f"{int(t):>10d}" for t in tk[2:2 + nda])
                       + f"   #{com}")
            i += 1
        br = width_new / gnew if gnew > 0 else 0.0
        out.append(f"   {br:16.8E}    {len(daughters)}  " + "  ".join(f"{d:>10d}" for d in daughters)
                   + f"   # {comment}")
    return "\n".join(out) + "\n"


def block_text(name, entries, comment=""):
    s = f"Block {name}   # {comment}\n"
    for k, (val, com) in entries.items():
        s += f" {k:>5d}  {val:16.8E}   # {com}\n"
    return s
