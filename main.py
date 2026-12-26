import os

_NEIGH_CACHE = {}
_TO_BIN_B = bytes.maketrans(b"?012345678", b"1000000000")
_EXTRA = (0, 0, 9, 16, 21, 25, 29, 32, 35)
_U = (0, 1, 3, 7, 15, 31, 63, 127, 255)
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


def _propagate(clues, rem_m, rem_u, nm=0, ns=0):
    fm = fs = 0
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
        for mask, target, cnt in clues:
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
            elif mask in dedup:
                if dedup[mask][1] != target:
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
                mi = ci[0]
                if not mi:
                    continue
                ti, li = ci[1], ci[2]
                for j in range(i + 1, n):
                    cj = clues[j]
                    mj = cj[0]
                    inter = mi & mj
                    if not inter:
                        continue
                    if inter == mi or inter == mj:
                        if inter == mi:
                            rm, rt, rl = mj ^ mi, cj[1] - ti, cj[2] - li
                            if rt < 0 or rt > rl:
                                return None
                            cj[0], cj[1], cj[2] = rm, rt, rl
                        else:
                            rm, rt, rl = mi ^ mj, ti - cj[1], li - cj[2]
                            if rt < 0 or rt > rl:
                                return None
                            ci[0], ci[1], ci[2] = rm, rt, rl
                            mi, ti, li = rm, rt, rl
                        changed = True
                        if rt == 0:
                            ns |= rm
                        elif rt == rl:
                            nm |= rm
                    elif ti != cj[1]:
                        if ti > cj[1]:
                            if ti - cj[1] == li - inter.bit_count():
                                nm |= mi ^ inter
                                ns |= mj ^ inter
                        elif cj[1] - ti == cj[2] - inter.bit_count():
                            nm |= mj ^ inter
                            ns |= mi ^ inter

        if not (nm or ns or changed):
            break
    return clues, rem_m, rem_u, fm, fs


def _gen_combos(new_list, total_cap, need):
    nn = len(new_list)
    if nn == 2:
        (c0, s0), (c1, s1) = new_list
        lo = need - c1
        if lo < 0:
            lo = 0
        hi = c0 if c0 < need else need
        if s0 >= 0 and s1 >= 0:
            return [(_U[v] << s0) | (_U[need - v] << s1) for v in range(lo, hi + 1)]
        if s0 >= 0:
            return [_U[v] << s0 for v in range(lo, hi + 1)]
        if s1 >= 0:
            return [_U[need - v] << s1 for v in range(lo, hi + 1)]
        return (0,)
    out = []
    append = out.append

    def rec(idx, cur_sum, rem_cap, state):
        if idx == nn:
            append(state)
            return
        cap_k, sh_k = new_list[idx]
        rem_after = rem_cap - cap_k
        lo = need - cur_sum - rem_after
        if lo < 0:
            lo = 0
        hi = need - cur_sum
        if hi > cap_k:
            hi = cap_k
        if sh_k >= 0:
            for v in range(lo, hi + 1):
                rec(idx + 1, cur_sum + v, rem_after, state | (_U[v] << sh_k))
        else:
            for v in range(lo, hi + 1):
                rec(idx + 1, cur_sum + v, rem_after, state)

    rec(0, 0, total_cap, 0)
    return out


def _order_clues(clue_cls, multi_mask, extra):
    ordered, fut_cls, seen, rem = [], [], 0, list(range(len(clue_cls)))
    while len(rem) > 1:
        pref = []
        papp = pref.append
        acc = 0
        for c in rem:
            papp(acc)
            acc |= clue_cls[c]
        unseen = ~seen
        suf = best_p = best_fut = 0
        bt, bc, bkn = 3, 0, 0
        for p in range(len(rem) - 1, -1, -1):
            cm = clue_cls[rem[p]]
            kn = (cm & unseen).bit_count()
            tier = kn if kn < 2 else 2
            if tier <= bt:
                fut = pref[p] | suf
                act = (seen | cm) & fut
                cost = act.bit_count() << 4
                if tier < bt or cost <= bc:
                    if multi_mask:
                        mt = act & multi_mask
                        while mt:
                            lsb = mt & -mt
                            cost += extra[lsb]
                            mt ^= lsb
                    if tier < bt or cost < bc or (cost == bc and kn <= bkn):
                        bt, bc, bkn, best_p, best_fut = tier, cost, kn, p, fut
            suf |= cm
        chosen = rem.pop(best_p)
        ordered.append(chosen)
        fut_cls.append(best_fut)
        seen |= clue_cls[chosen]
    return ordered + rem, fut_cls + [0]


def _solve_component(comp_clues, min_w, max_w):
    n_cl = len(comp_clues)
    if n_cl == 1:
        _, ct, _ = comp_clues[0]
        return (1 << ct, None) if min_w <= ct <= max_w else (0, None)

    var_sig = {}
    vget = var_sig.get
    for ci, (cm, _, _) in enumerate(comp_clues):
        bit = 1 << ci
        while cm:
            lsb = cm & -cm
            var_sig[lsb] = vget(lsb, 0) | bit
            cm ^= lsb

    sig_caps = {}
    sget = sig_caps.get
    for sig in var_sig.values():
        sig_caps[sig] = sget(sig, 0) + 1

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
    seen = prev_act = used_bits = seen_cap = 0
    dp, bwd_steps = {0: 1}, []

    for cl, fut in zip(ordered, fut_cls):
        cm, ct = clue_cls[cl], comp_clues[cl][1]
        next_seen = seen | cm
        next_act = next_seen & fut
        old_mask = 0
        tmp = cm & seen
        while tmp:
            lsb = tmp & -tmp
            old_mask |= clane[lsb.bit_length() - 1]
            tmp ^= lsb
        die = prev_act & ~next_act
        while die:
            lsb = die & -die
            used_bits ^= clane[lsb.bit_length() - 1]
            die ^= lsb
        keep_mask = used_bits

        new_list, new_cap, new_lm, dead_cap = [], 0, 0, 0
        tmp = cm & ~seen
        while tmp:
            lsb = tmp & -tmp
            c = lsb.bit_length() - 1
            cap = cls_caps[c]
            new_cap += cap
            if next_act & lsb:
                lm, pos = _U[cap], 0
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
        lo_w = min_w - (tot_cap - seen_cap)
        if lo_w < 0:
            lo_w = 0
        if lo_w > max_w:
            return 0, None
        keep_w = ((1 << (max_w + 1)) - 1) ^ ((1 << lo_w) - 1)

        if not fut:
            fw = 0
            for s, wm in dp.items():
                need = ct - (s & old_mask).bit_count()
                if 0 <= need <= new_cap:
                    fw |= (wm << need) & keep_w
            if not fw:
                return 0, None
            bwd_steps.append((dp, ct, old_mask, 0, None, new_list, 0, dead_cap, new_cap))
            return fw, bwd_steps

        nxt, cbn = {}, None
        nn = len(new_list)
        if nn == 0:
            for s, wm in dp.items():
                if (s & old_mask).bit_count() == ct and (nwm := wm & keep_w):
                    ns = s & keep_mask
                    if ns in nxt:
                        nxt[ns] |= nwm
                    else:
                        nxt[ns] = nwm
        elif nn == 1:
            c0, sh0 = new_list[0]
            if sh0 >= 0:
                for s, wm in dp.items():
                    need = ct - (s & old_mask).bit_count()
                    if 0 <= need <= c0 and (nwm := (wm << need) & keep_w):
                        ns = (s & keep_mask) | (_U[need] << sh0)
                        if ns in nxt:
                            nxt[ns] |= nwm
                        else:
                            nxt[ns] = nwm
            else:
                for s, wm in dp.items():
                    need = ct - (s & old_mask).bit_count()
                    if 0 <= need <= c0 and (nwm := (wm << need) & keep_w):
                        ns = s & keep_mask
                        if ns in nxt:
                            nxt[ns] |= nwm
                        else:
                            nxt[ns] = nwm
        else:
            cbn = [None] * (new_cap + 1)
            for s, wm in dp.items():
                need = ct - (s & old_mask).bit_count()
                if 0 <= need <= new_cap and (nwm := (wm << need) & keep_w):
                    cb = cbn[need]
                    if cb is None:
                        cb = cbn[need] = _gen_combos(new_list, new_cap, need)
                    base_s = s & keep_mask
                    for na in cb:
                        ns = base_s | na
                        if ns in nxt:
                            nxt[ns] |= nwm
                        else:
                            nxt[ns] = nwm
        if not nxt:
            return 0, None

        bwd_steps.append((dp, ct, old_mask, keep_mask, cbn, new_list, new_lm, dead_cap, new_cap))
        dp, seen, prev_act = nxt, next_seen, next_act

    final_w = dp.get(0, 0)
    return (final_w, bwd_steps) if final_w else (0, None)


def _backward_forced(allow_w, bwd_steps):
    if bwd_steps is None:
        return 0, 0
    back = {0: allow_w}
    mines = safe = 0

    for layer, ct, old_mask, keep_mask, cbn, new_list, new_lm, dead_cap, new_cap in reversed(bwd_steps):
        nxt_back, step_or, step_and = {}, 0, new_lm
        dp_ok = dnf_ok = dead_cap == 0

        if cbn is None:
            if not new_list:
                for s, wm in layer.items():
                    if (s & old_mask).bit_count() == ct:
                        ns = s & keep_mask
                        if ns in back and (feas := back[ns] & wm):
                            nxt_back[s] = feas
            else:
                c0, sh0 = new_list[0]
                if sh0 >= 0:
                    for s, wm in layer.items():
                        need = ct - (s & old_mask).bit_count()
                        if 0 <= need <= c0:
                            na = _U[need] << sh0
                            ns = (s & keep_mask) | na
                            if ns in back and (feas := (back[ns] >> need) & wm):
                                nxt_back[s] = feas
                                step_or |= na
                                step_and &= na
                else:
                    for s, wm in layer.items():
                        need = ct - (s & old_mask).bit_count()
                        if 0 <= need <= c0:
                            ns = s & keep_mask
                            if ns in back and (feas := (back[ns] >> need) & wm):
                                nxt_back[s] = feas
                                if need > 0:
                                    dp_ok = True
                                if need < c0:
                                    dnf_ok = True
        else:
            for s, wm in layer.items():
                need = ct - (s & old_mask).bit_count()
                if 0 <= need <= new_cap and (cb := cbn[need]):
                    base_s, sb = s & keep_mask, 0
                    for na in cb:
                        ns = base_s | na
                        if ns in back and (feas := (back[ns] >> need) & wm):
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
                lm = _U[cap] << sh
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
    flat = b"".join(grid) if (grid and isinstance(grid[0], bytes)) else "".join(grid).encode("ascii")
    u_mask = int(flat[::-1].translate(_TO_BIN_B), 2)
    clues, nm, ns = [], 0, 0
    capp = clues.append
    for i, b in enumerate(flat):
        if b != 63:
            t = b - 48
            cm = neigh[i] & u_mask
            if not cm:
                if t:
                    return 0, 0
            elif t == 0:
                ns |= cm
            else:
                cnt = cm.bit_count()
                if t == cnt:
                    nm |= cm
                elif t < 0 or t > cnt:
                    return 0, 0
                else:
                    capp([cm, t, cnt])
    prop = _propagate(clues, total_m, u_mask, nm, ns)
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
