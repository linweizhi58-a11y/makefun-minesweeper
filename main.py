import os

_NEIGH_CACHE = {}
_TO_BIN = str.maketrans("?012345678", "1000000000")
_TO_BIN_B = bytes.maketrans(b"?012345678", b"1000000000")
_EXTRA = (0, 0, 9, 16, 21, 25, 29, 32, 35)
_RD = getattr(os, "O_BINARY", 0)
_WR = os.O_WRONLY | os.O_CREAT | os.O_TRUNC | _RD


def _get_neigh_masks(rows, cols):
    key = (rows, cols)
    if key not in _NEIGH_CACHE:
        _NEIGH_CACHE[key] = tuple(
            sum(
                1 << (nr * cols + nc)
                for nr in range(max(0, r - 1), min(rows, r + 2))
                for nc in range(max(0, c - 1), min(cols, c + 2))
                if nr != r or nc != c
            )
            for r in range(rows)
            for c in range(cols)
        )
    return _NEIGH_CACHE[key]


def _propagate(clues, rem_m, rem_u):
    nm = ns = fm = fs = 0
    while True:
        if nm & ns:
            return None
        fa = nm | ns
        if fa:
            fm |= nm
            fs |= ns
            rem_m -= nm.bit_count()
            rem_u &= ~fa
        dedup = {}
        nm2 = ns2 = 0
        for mask, target, _ in clues:
            if fa and (mask & fa):
                target -= (mask & nm).bit_count()
                mask &= ~fa
            cnt = mask.bit_count()
            if target < 0 or target > cnt:
                return None
            if target == 0:
                ns2 |= mask
            elif target == cnt:
                nm2 |= mask
            elif (prev := dedup.get(mask)) is not None:
                if prev[1] != target:
                    return None
            else:
                dedup[mask] = [mask, target, cnt]
        clues, nm, ns = list(dedup.values()), nm2, ns2

        ru = rem_u.bit_count()
        if rem_m < 0 or rem_m > ru:
            return None
        if rem_m == 0:
            ns |= rem_u
        elif rem_m == ru:
            nm |= rem_u

        changed, n = False, len(clues)
        if not (nm or ns) and n > 1:
            clues.sort(key=lambda x: x[2])
            for i in range(n):
                ci = clues[i]
                if not ci[0]:
                    continue
                for j in range(i + 1, n):
                    cj = clues[j]
                    inter = ci[0] & cj[0]
                    if not inter:
                        continue
                    if inter == ci[0] or inter == cj[0]:
                        sub, sup = (ci, cj) if inter == ci[0] else (cj, ci)
                        rm, rt, rl = sup[0] ^ sub[0], sup[1] - sub[1], sup[2] - sub[2]
                        if rt < 0 or rt > rl:
                            return None
                        sup[0], sup[1], sup[2], changed = rm, rt, rl, True
                        if rt == 0:
                            ns |= rm
                        elif rt == rl:
                            nm |= rm
                    elif ci[1] != cj[1]:
                        hi, lo = (ci, cj) if ci[1] > cj[1] else (cj, ci)
                        if hi[1] - lo[1] == hi[2] - inter.bit_count():
                            nm |= hi[0] ^ inter
                            ns |= lo[0] ^ inter

        if not (nm or ns or changed):
            break
    return clues, rem_m, rem_u, fm, fs


def _lane_mask(bits, clane):
    out = 0
    while bits:
        lsb = bits & -bits
        out |= clane[lsb.bit_length() - 1]
        bits ^= lsb
    return out


def _gen_combos(new_list, total_cap, need):
    out, nn = [], len(new_list)

    def rec(idx, cur_sum, rem_cap, state):
        if idx == nn:
            out.append(state)
            return
        cap_k, sh_k = new_list[idx]
        rem_after = rem_cap - cap_k
        for v in range(max(0, need - cur_sum - rem_after), min(cap_k, need - cur_sum) + 1):
            nxt = state | (((1 << v) - 1) << sh_k) if sh_k >= 0 else state
            rec(idx + 1, cur_sum + v, rem_after, nxt)

    rec(0, 0, total_cap, 0)
    return tuple(out)


def _order_clues(clue_cls, multi_mask, extra):
    ordered, fut_cls, seen, rem = [], [], 0, list(range(len(clue_cls)))
    while len(rem) > 1:
        pref, acc = [], 0
        for c in rem:
            pref.append(acc)
            acc |= clue_cls[c]
        suf, best_p, best_sc, best_fut = 0, 0, (3, 0, 0), 0
        for p in range(len(rem) - 1, -1, -1):
            cm = clue_cls[rem[p]]
            kn = (cm & ~seen).bit_count()
            tier = kn if kn < 2 else 2
            if tier <= best_sc[0]:
                fut = pref[p] | suf
                act = (seen | cm) & fut
                cost = act.bit_count() << 4
                mt = act & multi_mask
                while mt:
                    lsb = mt & -mt
                    cost += extra[lsb]
                    mt ^= lsb
                sc = (tier, cost, kn)
                if sc <= best_sc:
                    best_sc, best_p, best_fut = sc, p, fut
            suf |= cm
        chosen = rem.pop(best_p)
        ordered.append(chosen)
        fut_cls.append(best_fut)
        seen |= clue_cls[chosen]
    return ordered + rem, fut_cls + [0]


def _solve_component(comp_clues, min_w, max_w):
    n_cl = len(comp_clues)
    var_sig = {}
    for ci, (cm, _, _) in enumerate(comp_clues):
        bit = 1 << ci
        while cm:
            lsb = cm & -cm
            var_sig[lsb] = var_sig.get(lsb, 0) | bit
            cm ^= lsb

    sig_caps = {}
    for sig in var_sig.values():
        sig_caps[sig] = sig_caps.get(sig, 0) + 1

    cls_caps = list(sig_caps.values())
    tot_cap = len(var_sig)
    clue_cls, multi_mask, extra = [0] * n_cl, 0, {}
    for ci, (sig, cap) in enumerate(sig_caps.items()):
        bit = 1 << ci
        if cap > 1:
            multi_mask |= bit
            extra[bit] = _EXTRA[cap]
        while sig:
            lsb = sig & -sig
            clue_cls[lsb.bit_length() - 1] |= bit
            sig ^= lsb

    ordered, fut_cls = _order_clues(clue_cls, multi_mask, extra)
    clane = [0] * len(cls_caps)
    seen = prev_act = seen_cap = 0
    dp, bwd_steps = {0: 1}, []

    for cl, fut in zip(ordered, fut_cls):
        cm, ct = clue_cls[cl], comp_clues[cl][1]
        next_seen = seen | cm
        next_act = next_seen & fut
        old_mask = _lane_mask(cm & seen, clane)
        keep_mask = _lane_mask(prev_act & next_act, clane)
        used_bits = keep_mask

        new_list, new_cap, new_lm, dead_cap = [], 0, 0, 0
        tmp = cm & ~seen
        while tmp:
            lsb = tmp & -tmp
            c = lsb.bit_length() - 1
            cap = cls_caps[c]
            new_cap += cap
            if next_act & lsb:
                lm, pos = (1 << cap) - 1, 0
                while used_bits & lm:
                    lm <<= 1
                    pos += 1
                used_bits |= lm
                clane[c] = lm
                new_lm |= lm
                new_list.append((cap, pos))
            else:
                dead_cap = cap
                new_list.append((cap, -1))
            tmp ^= lsb

        seen_cap += new_cap
        lo_w = max(0, min_w - (tot_cap - seen_cap))
        if lo_w > max_w:
            return 0, None
        keep_w = ((1 << (max_w + 1)) - 1) ^ ((1 << lo_w) - 1)

        nxt, cbn = {}, {}
        nget, cget = nxt.get, cbn.get
        for s, wm in dp.items():
            need = ct - (s & old_mask).bit_count()
            if 0 <= need <= new_cap and (nwm := (wm << need) & keep_w):
                cb = cget(need)
                if cb is None:
                    cb = cbn[need] = _gen_combos(new_list, new_cap, need)
                base_s = s & keep_mask
                for na in cb:
                    ns = base_s | na
                    nxt[ns] = nget(ns, 0) | nwm
        if not nxt:
            return 0, None

        bwd_steps.append((dp, ct, old_mask, keep_mask, cbn, new_list, new_lm, dead_cap))
        dp, seen, prev_act = nxt, next_seen, next_act

    final_w = dp.get(0, 0)
    return (final_w, bwd_steps) if final_w else (0, None)


def _backward_forced(allow_w, bwd_steps):
    back = {0: allow_w}
    mines = safe = 0

    for layer, ct, old_mask, keep_mask, cbn, new_list, new_lm, dead_cap in reversed(bwd_steps):
        bget, cget = back.get, cbn.get
        nxt_back, step_or, step_and = {}, 0, new_lm
        dp_ok = dnf_ok = dead_cap == 0

        for s, wm in layer.items():
            if cb := cget(need := ct - (s & old_mask).bit_count()):
                base_s, sb = s & keep_mask, 0
                for na in cb:
                    m = bget(base_s | na, 0)
                    if m and (feas := (m >> need) & wm):
                        sb |= feas
                        step_or |= na
                        step_and &= na
                        if not (dp_ok and dnf_ok):
                            dn = need - na.bit_count()
                            dp_ok |= dn > 0
                            dnf_ok |= dn < dead_cap
                if sb:
                    nxt_back[s] = sb

        for cap, sh in new_list:
            if sh >= 0:
                lm = ((1 << cap) - 1) << sh
                if not (step_or & lm):
                    safe += cap
                elif (step_and & lm) == lm:
                    mines += cap
            elif not dp_ok:
                safe += cap
            elif not dnf_ok:
                mines += cap
        back = nxt_back

    return mines, safe


def solve_board(r_cnt, c_cnt, total_m, grid):
    neigh = _get_neigh_masks(r_cnt, c_cnt)
    if grid and isinstance(grid[0], bytes):
        flat = b"".join(grid)
        u_mask = int(flat[::-1].translate(_TO_BIN_B), 2)
        clues = [[neigh[i] & u_mask, b - 48, 0] for i, b in enumerate(flat) if b != 63]
    else:
        flat = "".join(grid)
        u_mask = int(flat[::-1].translate(_TO_BIN), 2)
        clues = [[neigh[i] & u_mask, ord(ch) - 48, 0] for i, ch in enumerate(flat) if ch != "?"]
    prop = _propagate(clues, total_m, u_mask)
    if prop is None:
        return 0, 0
    items, rem_m, rem_u, fm, fs = prop
    km, ks = fm.bit_count(), fs.bit_count()
    if not rem_u:
        return km, ks

    comps, all_c = [], 0
    while items:
        cc, cm, items = [items[0]], items[0][0], items[1:]
        while add := [x for x in items if x[0] & cm]:
            cc.extend(add)
            items = [x for x in items if not (x[0] & cm)]
            for x in add:
                cm |= x[0]
        all_c |= cm
        comps.append((cc, cm))

    f_cnt = (rem_u & ~all_c).bit_count()
    comps.sort(key=lambda x: x[1].bit_count())
    last_k = len(comps) - 1
    solved, cp, full_m = [], 1, (1 << (rem_m + 1)) - 1
    for ki, (cc, cm) in enumerate(comps):
        lo = max(0, rem_m - f_cnt - (cp.bit_length() - 1)) if ki == last_k else 0
        hi = min(cm.bit_count(), rem_m - ((cp & -cp).bit_length() - 1))
        if lo > hi:
            return 0, 0
        wm, pack = _solve_component(cc, lo, hi)
        solved.append((wm, pack, cp))
        np, tw = 0, wm
        while tw:
            lsb = tw & -tw
            np |= cp << (lsb.bit_length() - 1)
            tw ^= lsb
        cp = np & full_m
        if not cp:
            return 0, 0

    allowed = full_m ^ ((1 << max(0, rem_m - f_cnt)) - 1)
    gset = cp & allowed
    if not gset:
        return 0, 0

    can = allowed
    for wm, pack, pp in reversed(solved):
        ncan, ah, tw = 0, 0, wm
        while tw:
            lsb = tw & -tw
            sh = can >> (lsb.bit_length() - 1)
            if sh & pp:
                ncan |= sh
                ah |= lsb
            tw ^= lsb
        can = ncan & pp
        mc, sc = _backward_forced(ah, pack)
        km += mc
        ks += sc

    if f_cnt:
        if rem_m >= f_cnt and gset == (1 << (rem_m - f_cnt)):
            km += f_cnt
        elif gset == (1 << rem_m):
            ks += f_cnt
    return km, ks


def _read_all(fd):
    data = os.read(fd, 65536)
    if len(data) == 65536:
        while chunk := os.read(fd, 65536):
            data += chunk
    return data


def solve_bytes(data):
    tokens = data.split()
    if not tokens:
        return b""
    it = iter(tokens)
    out = []
    for _ in range(int(next(it))):
        r, c, m = int(next(it)), int(next(it)), int(next(it))
        mines, safe = solve_board(r, c, m, [next(it) for _ in range(r)])
        out.append(b"%d %d" % (mines, safe))
    return b"\n".join(out) + b"\n"


def solve_text(text):
    return solve_bytes(text.encode("ascii")).decode("ascii")


def process_directory(input_dir="/input", output_dir="/output"):
    try:
        files = [f for f in os.listdir(input_dir) if f.endswith(".in")]
    except OSError:
        return False
    if not files:
        return False
    for name in files:
        fd_in = os.open(input_dir + "/" + name, _RD)
        raw = _read_all(fd_in)
        if _RD:
            os.close(fd_in)
        res = solve_bytes(raw)
        out_path = output_dir + "/" + name[:-3] + ".out"
        try:
            fd_out = os.open(out_path, _WR, 0o644)
        except FileNotFoundError:
            os.makedirs(output_dir, exist_ok=True)
            fd_out = os.open(out_path, _WR, 0o644)
        if res:
            os.write(fd_out, res)
        if _RD:
            os.close(fd_out)
    return True


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    if not process_directory(in_dir, out_dir):
        res = solve_bytes(_read_all(0))
        if res:
            os.write(1, res)


if __name__ == "__main__":
    main()
