import os
import sys

_NEIGH_CACHE = {}
_TO_BIN = str.maketrans("?012345678", "1000000000")
_U = (0, 1, 3, 7, 15, 31, 63, 127, 255, 511, 1023)
_EXTRA = (0, 0, 9, 16, 21, 25, 29, 32, 35)


def _get_neigh_masks(r_cnt, c_cnt):
    tbl = _NEIGH_CACHE.get((r_cnt, c_cnt))
    if tbl is not None:
        return tbl
    out = [0] * (r_cnt * c_cnt)
    for r in range(r_cnt):
        r0 = r - 1 if r else 0
        r1 = r + 2 if r + 1 < r_cnt else r_cnt
        base = r * c_cnt
        for c in range(c_cnt):
            c0 = c - 1 if c else 0
            c1 = c + 2 if c + 1 < c_cnt else c_cnt
            me = base + c
            m = 0
            for nr in range(r0, r1):
                nb = nr * c_cnt
                for nc in range(c0, c1):
                    idx = nb + nc
                    if idx != me:
                        m |= 1 << idx
            out[me] = m
    tbl = tuple(out)
    _NEIGH_CACHE[(r_cnt, c_cnt)] = tbl
    return tbl


def _dedup_apply(masks, targets, fa, fm):
    d = {}
    dg = d.get
    for i in range(len(masks)):
        m = masks[i]
        t = targets[i]
        if fa and (m & fa):
            t -= (m & fm).bit_count()
            m &= ~fa
            if not m:
                if t:
                    return None, None
                continue
            if t < 0 or t > m.bit_count():
                return None, None
        elif not m:
            if t:
                return None, None
            continue
        p = dg(m)
        if p is not None:
            if p != t:
                return None, None
        else:
            d[m] = t
    return list(d.keys()), list(d.values())


def _propagate(masks, targets, rem_m, rem_u, fm, fs):
    if fm or fs:
        rem_m -= fm.bit_count()
        fa = fm | fs
        rem_u &= ~fa
        if masks:
            masks, targets = _dedup_apply(masks, targets, fa, fm)
            if masks is None:
                return False, (), 0, 0, 0, 0
    while True:
        ru = rem_u.bit_count()
        if rem_m < 0 or rem_m > ru:
            return False, (), 0, 0, 0, 0
        if ru == 0:
            return (False, (), 0, 0, 0, 0) if masks else (True, (), 0, 0, fm, fs)
        nm = ns = 0
        if rem_m == 0:
            ns = rem_u
        elif rem_m == ru:
            nm = rem_u
        n = len(masks)
        lens = None
        if not (nm or ns):
            lens = [0] * n
            for i in range(n):
                m, t = masks[i], targets[i]
                cnt = m.bit_count()
                lens[i] = cnt
                if t < 0 or t > cnt:
                    return False, (), 0, 0, 0, 0
                if t == 0:
                    ns |= m
                elif t == cnt:
                    nm |= m
        chg = False
        if not (nm or ns) and n > 1:
            if any(lens[i] < lens[i - 1] for i in range(1, n)):
                o = sorted(range(n), key=lens.__getitem__)
                masks = [masks[k] for k in o]
                targets = [targets[k] for k in o]
                lens = [lens[k] for k in o]
            for i in range(n):
                m1 = masks[i]
                if not m1:
                    continue
                t1, l1 = targets[i], lens[i]
                for j in range(i + 1, n):
                    m2 = masks[j]
                    if not m2:
                        continue
                    it = m1 & m2
                    if not it:
                        continue
                    if it == m1:
                        m2 ^= m1
                        t2, l2 = targets[j] - t1, lens[j] - l1
                        if t2 < 0 or t2 > l2:
                            return False, (), 0, 0, 0, 0
                        masks[j], targets[j], lens[j] = m2, t2, l2
                        chg = True
                        if t2 == 0:
                            ns |= m2
                        elif t2 == l2:
                            nm |= m2
                    elif it == m2:
                        m1 ^= m2
                        t1 -= targets[j]
                        l1 -= lens[j]
                        if t1 < 0 or t1 > l1:
                            return False, (), 0, 0, 0, 0
                        masks[i], targets[i], lens[i] = m1, t1, l1
                        chg = True
                        if t1 == 0:
                            ns |= m1
                        elif t1 == l1:
                            nm |= m1
                        if not m1:
                            break
                    else:
                        dt = t1 - targets[j]
                        if dt > 0 and dt == l1 - it.bit_count():
                            nm |= m1 ^ it
                            ns |= m2 ^ it
                        elif dt < 0 and -dt == lens[j] - it.bit_count():
                            nm |= m2 ^ it
                            ns |= m1 ^ it
        if nm & ns:
            return False, (), 0, 0, 0, 0
        if not (nm or ns):
            if not chg:
                break
            masks, targets = _dedup_apply(masks, targets, 0, 0)
        else:
            fa = nm | ns
            fm |= nm
            fs |= ns
            rem_m -= nm.bit_count()
            rem_u &= ~fa
            masks, targets = _dedup_apply(masks, targets, fa, nm)
        if masks is None:
            return False, (), 0, 0, 0, 0
    return True, list(zip(masks, targets)), rem_m, rem_u, fm, fs


def _gen_combos(nl, suf, need):
    nn = len(nl)
    U = _U
    if nn == 2:
        (_, c0, s0), (_, c1, s1) = nl
        lo = 0 if need < c1 else need - c1
        hi = need if need < c0 else c0
        if lo > hi:
            return ()
        if s0 < 0 and s1 < 0:
            return (0,)
        res = []
        for v in range(lo, hi + 1):
            st = 0
            if s0 >= 0:
                st = (U[v] if v <= 10 else (1 << v) - 1) << s0
            if s1 >= 0:
                w = need - v
                st |= (U[w] if w <= 10 else (1 << w) - 1) << s1
            res.append(st)
        return tuple(res)
    merged = set()
    madd = merged.add
    def rec(idx, cs, st):
        if idx == nn:
            madd(st)
            return
        _, ck, sk = nl[idx]
        lo = need - cs - suf[idx]
        if lo < 0:
            lo = 0
        hi = need - cs
        if hi > ck:
            hi = ck
        if sk >= 0:
            for v in range(lo, hi + 1):
                rec(idx + 1, cs + v, st | ((U[v] if v <= 10 else (1 << v) - 1) << sk))
        else:
            for v in range(lo, hi + 1):
                rec(idx + 1, cs + v, st)
    rec(0, 0, 0)
    return tuple(merged)


def _solve_component(comp_clues, min_w, max_w):
    n_cl = len(comp_clues)
    if n_cl == 1:
        cm, ct = comp_clues[0]
        cap = cm.bit_count()
        if ct < 0 or ct > cap or ct < min_w or ct > max_w:
            return 0, None
        return 1 << ct, (cap if ct == cap else 0, cap if ct == 0 else 0)

    vsig = {}
    vg = vsig.get
    for ci in range(n_cl):
        tmp = comp_clues[ci][0]
        bit = 1 << ci
        while tmp:
            l = tmp & -tmp
            vsig[l] = vg(l, 0) | bit
            tmp ^= l
    scaps = {}
    sg = scaps.get
    for sig in vsig.values():
        scaps[sig] = sg(sig, 0) + 1
    csigs = list(scaps.keys())
    ccaps = list(scaps.values())
    n_cls = len(csigs)
    tot_cap = sum(ccaps)
    if min_w < 0:
        min_w = 0
    if max_w > tot_cap:
        max_w = tot_cap
    if min_w > max_w:
        return 0, None

    tgts = [ct for _, ct in comp_clues]
    ccls = [0] * n_cl
    mmask = 0
    extra = {}
    for ci in range(n_cls):
        cap = ccaps[ci]
        bit = 1 << ci
        if cap > 1:
            mmask |= bit
            extra[bit] = _EXTRA[cap] if cap <= 8 else ((cap + 1).bit_length() - 2) * 16
        tmp = csigs[ci]
        while tmp:
            l = tmp & -tmp
            ccls[l.bit_length() - 1] |= bit
            tmp ^= l

    ordered = []
    seen = 0
    rem = list(range(n_cl))
    for _ in range(n_cl):
        mr = len(rem)
        if mr == 1:
            ordered.append(rem[0])
            break
        zp = next((p for p in range(mr) if not (ccls[rem[p]] & ~seen)), -1)
        if zp >= 0:
            ordered.append(rem.pop(zp))
            continue
        pref = [0] * mr
        acc = 0
        for p in range(mr):
            pref[p] = acc
            acc |= ccls[rem[p]]
        suf = [0] * mr
        acc = 0
        for p in range(mr - 1, -1, -1):
            suf[p] = acc
            acc |= ccls[rem[p]]
        bp, bs = 0, None
        for p in range(mr):
            cm = ccls[rem[p]]
            kn = (cm & ~seen).bit_count()
            act = (seen | cm) & (pref[p] | suf[p])
            cost = act.bit_count() << 4
            if mmask:
                mt = act & mmask
                while mt:
                    l = mt & -mt
                    cost += extra[l]
                    mt ^= l
            sc = (0 if kn == 1 else 1, cost, kn)
            if bs is None or sc < bs:
                bs, bp = sc, p
        ch = rem.pop(bp)
        ordered.append(ch)
        seen |= ccls[ch]

    m_ord = len(ordered)
    futs = [0] * m_ord
    acc = 0
    for i in range(m_ord - 1, -1, -1):
        futs[i] = acc
        acc |= ccls[ordered[i]]

    csh = [0] * n_cls
    cfull = [(1 << c) - 1 for c in ccaps]
    ubits = seen = pact = scap = 0
    meta = []
    for i in range(m_ord):
        cl = ordered[i]
        cm, ct = ccls[cl], tgts[cl]
        om, nm = cm & seen, cm & ~seen
        nseen = seen | cm
        nact = nseen & futs[i]
        omask = kmask = 0
        t = om
        while t:
            l = t & -t
            c = l.bit_length() - 1
            omask |= cfull[c] << csh[c]
            t ^= l
        t = pact & nact
        while t:
            l = t & -t
            c = l.bit_length() - 1
            kmask |= cfull[c] << csh[c]
            t ^= l
        die = pact & ~nact
        while die:
            l = die & -die
            c = l.bit_length() - 1
            ubits &= ~(cfull[c] << csh[c])
            die ^= l
        nl, surv = [], []
        ncap = nlm = dbit = dcap = 0
        t = nm
        while t:
            l = t & -t
            c = l.bit_length() - 1
            cap = ccaps[c]
            ncap += cap
            if nact & l:
                pat = cfull[c]
                if cap == 1:
                    fb = (~ubits) & (ubits + 1)
                    pos = fb.bit_length() - 1
                    ubits |= fb
                else:
                    pos = 0
                    while ubits & (pat << pos):
                        pos += 1
                    ubits |= pat << pos
                csh[c] = pos
                lm = pat << pos
                nlm |= lm
                nl.append((c, cap, pos))
                surv.append((c, lm))
            else:
                dbit, dcap = l, cap
                nl.append((c, cap, -1))
            t ^= l
        scap += ncap
        nn = len(nl)
        nsuf = ()
        if nn > 2:
            acc = 0
            nsuf = [0] * nn
            for k in range(nn - 1, -1, -1):
                nsuf[k] = acc
                acc += nl[k][1]
        lw = min_w - (tot_cap - scap)
        if lw < 0:
            lw = 0
        if lw > max_w:
            return 0, None
        kw = ((1 << (max_w + 1)) - 1) ^ ((1 << lw) - 1)
        meta.append((ct, omask, kmask, nl, nsuf, ncap, kw, surv, nlm, dbit, dcap))
        seen, pact = nseen, nact

    dp = {0: 1}
    layers = [dp]
    cb_all = []
    U = _U
    last_i = m_ord - 1
    fw = 0
    for si in range(m_ord):
        ct, omask, kmask, nl, nsuf, ncap, kw, _, _, _, _ = meta[si]
        nn = len(nl)
        if si == last_i:
            if nn == 0:
                for s, wm in dp.items():
                    if (s & omask).bit_count() == ct:
                        fw |= wm & kw
            else:
                c0 = nl[0][1]
                for s, wm in dp.items():
                    need = ct - (s & omask).bit_count()
                    if 0 <= need <= c0:
                        fw |= (wm << need) & kw
            cb_all.append(None)
            break
        nxt = {}
        ng = nxt.get
        cbn = {} if nn >= 2 else None
        cb_all.append(cbn)
        if nn == 0:
            for s, wm in dp.items():
                if (s & omask).bit_count() == ct:
                    nwm = wm & kw
                    if nwm:
                        ns = s & kmask
                        nxt[ns] = ng(ns, 0) | nwm
        elif nn == 1:
            _, c0, s0 = nl[0]
            for s, wm in dp.items():
                need = ct - (s & omask).bit_count()
                if 0 <= need <= c0:
                    nwm = (wm << need) & kw
                    if nwm:
                        ns = (s & kmask) | (((U[need] if need <= 10 else (1 << need) - 1) << s0) if s0 >= 0 else 0)
                        nxt[ns] = ng(ns, 0) | nwm
        else:
            cg = cbn.get
            for s, wm in dp.items():
                need = ct - (s & omask).bit_count()
                if need < 0 or need > ncap:
                    continue
                nwm = (wm << need) & kw
                if not nwm:
                    continue
                cb = cg(need)
                if cb is None:
                    cb = _gen_combos(nl, nsuf, need)
                    cbn[need] = cb
                bs = s & kmask
                for na in cb:
                    ns = bs | na
                    nxt[ns] = ng(ns, 0) | nwm
        if not nxt:
            return 0, None
        dp = nxt
        layers.append(dp)
    return (fw, (layers, meta, cb_all, ccaps, n_cls)) if fw else (0, None)


def _backward_forced(allow_w, pack):
    layers, meta, cb_all, ccaps, n_cls = pack
    m_ord = len(meta)
    ep = enf = 0
    U = _U
    ct, omask, _, nl, _, _, _, _, _, _, _ = meta[m_ord - 1]
    back = {}
    if not nl:
        for s, wm in layers[m_ord - 1].items():
            if (s & omask).bit_count() == ct:
                f = wm & allow_w
                if f:
                    back[s] = f
    else:
        c0, cap0, _ = nl[0]
        b0 = 1 << c0
        for s, wm in layers[m_ord - 1].items():
            need = ct - (s & omask).bit_count()
            if 0 <= need <= cap0:
                f = (allow_w >> need) & wm
                if f:
                    back[s] = f
                    if need > 0:
                        ep |= b0
                    if need < cap0:
                        enf |= b0
    for i in range(m_ord - 2, -1, -1):
        ct, omask, kmask, nl, _, _, _, surv, nlm, dbit, dcap = meta[i]
        fwd = layers[i]
        nn = len(nl)
        bg = back.get
        nb = {}
        if nn == 0:
            for s, wm in fwd.items():
                if (s & omask).bit_count() == ct:
                    m = bg(s & kmask, 0)
                    if m:
                        f = m & wm
                        if f:
                            nb[s] = f
        elif nn == 1:
            c0, cap0, s0 = nl[0]
            b0 = 1 << c0
            for s, wm in fwd.items():
                need = ct - (s & omask).bit_count()
                if 0 <= need <= cap0:
                    m = bg((s & kmask) | (((U[need] if need <= 10 else (1 << need) - 1) << s0) if s0 >= 0 else 0), 0)
                    if m:
                        f = (m >> need) & wm
                        if f:
                            nb[s] = f
                            if need > 0:
                                ep |= b0
                            if need < cap0:
                                enf |= b0
        else:
            cg = cb_all[i].get
            sor, sand = 0, nlm
            dp_ok = dnf_ok = dbit == 0
            for s, wm in fwd.items():
                need = ct - (s & omask).bit_count()
                cb = cg(need)
                if not cb:
                    continue
                bs = s & kmask
                sb = 0
                for na in cb:
                    m = bg(bs | na, 0)
                    if m:
                        f = (m >> need) & wm
                        if f:
                            sb |= f
                            sor |= na
                            sand &= na
                            if not (dp_ok and dnf_ok):
                                dn = need - na.bit_count()
                                if dn > 0:
                                    dp_ok = True
                                if dn < dcap:
                                    dnf_ok = True
                if sb:
                    nb[s] = sb
            for ck, lmk in surv:
                bk = 1 << ck
                if sor & lmk:
                    ep |= bk
                if (sand & lmk) != lmk:
                    enf |= bk
            if dbit:
                if dp_ok:
                    ep |= dbit
                if dnf_ok:
                    enf |= dbit
        back = nb
    mc = sc = 0
    for c in range(n_cls):
        b = 1 << c
        if not (ep & b):
            sc += ccaps[c]
        elif not (enf & b):
            mc += ccaps[c]
    return mc, sc


def solve_board(r_cnt, c_cnt, total_m, grid):
    neigh = _get_neigh_masks(r_cnt, c_cnt)
    flat = "".join(grid)
    u_mask = int(flat[::-1].translate(_TO_BIN), 2)
    u_cnt = u_mask.bit_count()
    if u_cnt == 0 or total_m < 0 or total_m > u_cnt:
        return 0, 0
    clues = {}
    cg = clues.get
    fm = fs = 0
    tmp = ((1 << (r_cnt * c_cnt)) - 1) ^ u_mask
    while tmp:
        l = tmp & -tmp
        i = l.bit_length() - 1
        tmp ^= l
        t = ord(flat[i]) - 48
        m = neigh[i] & u_mask
        if not m:
            if t:
                return 0, 0
        elif t == 0:
            fs |= m
        else:
            cnt = m.bit_count()
            if t == cnt:
                fm |= m
            elif t < 0 or t > cnt:
                return 0, 0
            else:
                p = cg(m)
                if p is not None:
                    if p != t:
                        return 0, 0
                else:
                    clues[m] = t
    if fm & fs:
        return 0, 0
    ok, items, rem_m, rem_u, fm, fs = _propagate(list(clues.keys()), list(clues.values()), total_m, u_mask, fm, fs)
    if not ok:
        return 0, 0
    km, ks = fm.bit_count(), fs.bit_count()
    if not rem_u:
        return km, ks
    call = 0
    for cm, _ in items:
        call |= cm
    f_cnt = (rem_u & ~call).bit_count()
    if not items:
        return (km, ks + f_cnt) if rem_m == 0 else ((km + f_cnt, ks) if rem_m == f_cnt else (km, ks))
    m_cl = len(items)
    vis = [False] * m_cl
    comps = []
    for i in range(m_cl):
        if vis[i]:
            continue
        vis[i] = True
        q, cc, cm, h = [i], [], 0, 0
        while h < len(q):
            it = items[q[h]]
            h += 1
            cc.append(it)
            cm |= it[0]
            for j in range(m_cl):
                if not vis[j] and (items[j][0] & cm):
                    vis[j] = True
                    q.append(j)
        comps.append((cc, cm))
    kc = len(comps)
    if kc == 1:
        cc, cm = comps[0]
        lo = max(0, rem_m - f_cnt)
        hi = min(cm.bit_count(), rem_m)
        wm, pack = _solve_component(cc, lo, hi)
        if not wm:
            return 0, 0
        mc, sc = pack if len(cc) == 1 else _backward_forced(wm, pack)
        km += mc
        ks += sc
        if f_cnt:
            if rem_m >= f_cnt and wm == (1 << (rem_m - f_cnt)):
                km += f_cnt
            elif wm == (1 << rem_m):
                ks += f_cnt
        return km, ks
    comps.sort(key=lambda x: x[1].bit_count())
    res, prefix = [], [1]
    full_m = (1 << (rem_m + 1)) - 1
    for ki, (cc, cm) in enumerate(comps):
        cap_c = cm.bit_count()
        if ki == kc - 1:
            cp = prefix[-1]
            lo = max(0, rem_m - f_cnt - (cp.bit_length() - 1))
            hi = min(cap_c, rem_m - ((cp & -cp).bit_length() - 1))
        else:
            lo, hi = 0, min(cap_c, rem_m)
        wm, pack = _solve_component(cc, lo, hi)
        if not wm:
            return 0, 0
        res.append((len(cc), wm, pack))
        cp, np, tw = prefix[-1], 0, wm
        while tw:
            l = tw & -tw
            np |= cp << (l.bit_length() - 1)
            tw ^= l
        np &= full_m
        if not np:
            return 0, 0
        prefix.append(np)
    allowed = full_m ^ ((1 << max(0, rem_m - f_cnt)) - 1)
    gset = prefix[kc] & allowed
    if not gset:
        return 0, 0
    can = allowed
    for ki in range(kc - 1, -1, -1):
        n_cl, wm, pack = res[ki]
        pp, ncan, ah, tw = prefix[ki], 0, 0, wm
        while tw:
            l = tw & -tw
            sh = can >> (l.bit_length() - 1)
            if sh & pp:
                ncan |= sh
                ah |= l
            tw ^= l
        if not ncan:
            return 0, 0
        can = ncan & pp
        mc, sc = pack if n_cl == 1 else _backward_forced(ah, pack)
        km += mc
        ks += sc
    if f_cnt:
        if rem_m >= f_cnt and gset == (1 << (rem_m - f_cnt)):
            km += f_cnt
        elif gset == (1 << rem_m):
            ks += f_cnt
    return km, ks


def solve_text(text):
    tokens = text.split()
    if not tokens:
        return ""
    it = iter(tokens)
    t_cnt = int(next(it))
    out = []
    app = out.append
    for _ in range(t_cnt):
        r = int(next(it))
        c = int(next(it))
        m = int(next(it))
        mines, safe = solve_board(r, c, m, [next(it) for _ in range(r)])
        app(f"{mines} {safe}")
    return "\n".join(out) + "\n"


def process_directory(input_dir="/input", output_dir="/output"):
    if not os.path.isdir(input_dir):
        return False
    in_files = sorted(
        f for f in os.listdir(input_dir)
        if f.endswith(".in") and os.path.isfile(os.path.join(input_dir, f))
    )
    if not in_files:
        return False
    os.makedirs(output_dir, exist_ok=True)
    for fname in in_files:
        with open(os.path.join(input_dir, fname), "rb") as fin:
            res = solve_text(fin.read().decode("ascii"))
        with open(os.path.join(output_dir, fname[:-3] + ".out"), "wb") as fout:
            fout.write(res.encode("ascii"))
    return True


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    if process_directory(in_dir, out_dir):
        return
    res = solve_text(sys.stdin.buffer.read().decode("ascii"))
    if res:
        sys.stdout.buffer.write(res.encode("ascii"))


if __name__ == "__main__":
    main()
