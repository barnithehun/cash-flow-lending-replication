########################## ACCOUNTING ##########################
# What happens to the firms of an equilibrium in the next period: production, default, liquidation, reorganization.
# Used for the resource constraint, the default rates and the event study.

# firms that continue: neither exit nor default at the current state
continuing(E) = (E.SumPol[1:end-1, 6] .== 0) .& (E.SumPol[1:end-1, 7] .== 0)
cont_mass(E) = E.mu .* continuing(E)
# entrants that continue, and producing firms (k' > 0)
entrants(E) = E.m .* E.f0 .* continuing(E)
producing(E) = E.SumPol[1:end-1, 3] .> 0

# events(E): one row for each continuing state s, next productivity e' and grid point next to x'. For a firm in s: probability of
# the row (prob), of default (pdef) and of liquidation in default (liq); chosen = 1 if the firm defaults by choice there.
# land is the state of a firm that repays; r1 (weight rw) and r2 are the states of a reorganized firm.
function events(E)
    S, p, w = E.SumPol, E.params, E.wage
    x_size, e_size, _, _ = gridsize()
    x_grid, e_vals, P, V = S[1:x_size, 1], exp.(E.e_chain.state_values), E.e_chain.p, S[:, 18]

    # value at x, interpolated as in FirmOptim
    function V_at(x, e_i)
        base = (e_i - 1) * x_size
        j = searchsortedlast(x_grid, x)
        1 <= j < x_size || return V[(j <= 0 ? 1 : x_size) + base]
        t = (x - x_grid[j]) / (x_grid[j+1] - x_grid[j])
        return (1 - t) * V[j + base] + t * V[j + 1 + base]
    end

    ev = (s = Int[], e_next = Int[], land = Int[], prob = Float64[], pdef = Float64[], chosen = Float64[], liq = Float64[],
          k = Float64[], b = Float64[], y = Float64[], lab = Float64[], profit = Float64[], V_reo = Float64[], zeta = Float64[],
          r1 = Int[], rw = Float64[], r2 = Int[])
    for s in findall(continuing(E))
        k, b, e_i = S[s, 3], S[s, 4], (s - 1) ÷ x_size + 1
        zeta = b >= p.cap ? p.zeta : p.zeta_s
        for e_n in 1:e_size
            base = (e_n - 1) * x_size
            x_next = fn_X(k, b, e_vals[e_n], w, p)
            V_reo = V_at(x_next + b, e_n)
            liq = fn_Gam(V_reo, k, zeta, p)
            r_close, rw, r_far = landing(x_next + b, x_grid)
            x_close, cw, x_far = landing(x_next, x_grid)
            for (x_i, weight) in ((x_close, cw), (x_far, 1 - cw))
                x_i == 0 && continue
                chosen = S[x_i + base, 7]
                push!(ev.s, s); push!(ev.e_next, e_n); push!(ev.land, x_i + base); push!(ev.prob, P[e_i, e_n] * weight)
                push!(ev.pdef, chosen + (1 - chosen) * p.P_x); push!(ev.chosen, chosen); push!(ev.liq, liq)
                push!(ev.k, k); push!(ev.b, b); push!(ev.y, fn_Y(k, e_vals[e_n], w, p)); push!(ev.lab, fn_L(k, e_vals[e_n], w, p))
                push!(ev.profit, fn_Pi(k, e_vals[e_n], w, p)); push!(ev.V_reo, V_reo); push!(ev.zeta, zeta)
                push!(ev.r1, r_close + base); push!(ev.rw, rw); push!(ev.r2, r_far == 0 ? 0 : r_far + base)
            end
        end
    end
    return ev
end

# by_state: expected value of v next period for a firm in each state
function by_state(ev, v, n)
    out = zeros(n)
    for i in eachindex(ev.s)
        out[ev.s[i]] += ev.prob[i] * v[i]
    end
    return out
end

# transitions: T[s', s] for all surviving firms, and Treo for the reorganized firms alone
function transitions(ev, n)
    reo = ev.prob .* ev.pdef .* (1 .- ev.liq)
    two = ev.r2 .!= 0
    Treo = sparse(ev.r1, ev.s, reo .* ev.rw, n, n) + sparse(ev.r2[two], ev.s[two], reo[two] .* (1 .- ev.rw[two]), n, n)
    T = sparse(ev.land, ev.s, ev.prob .* (1 .- ev.pdef), n, n) + Treo
    return T, Treo
end

# resources(E): the resource constraint C = Y - I - Psi (Section 3.4 and Table F.1), with labor supply normalized to 10,000
function resources(E; ev = events(E))
    p, mass = E.params, cont_mass(E)[ev.s] .* ev.prob
    scale = 10000 / sum(mass .* ev.lab)
    total(v) = scale * sum(mass .* v)
    liq, reo = ev.pdef .* ev.liq, ev.pdef .* (1 .- ev.liq)

    Y         = total(ev.y)
    I_net     = p.delta * total(ev.k) + (1 - p.phi_a) * (1 - p.delta) * total(liq .* ev.k)     # includes the capital lost in liquidation
    op_costs  = p.pc * scale * sum(cont_mass(E))
    entry_costs = scale * E.m * E.c_e
    lost_prof = total(liq .* ev.profit)
    reo_fixed = total(reo .* ev.zeta)
    reo_value = (1 - p.phi_c_hh) * total(reo .* ev.V_reo)
    C = Y - I_net - op_costs - entry_costs - lost_prof - reo_fixed - reo_value
    return (Y = Y, I = I_net, op_costs = op_costs, entry_costs = entry_costs, lost_profits = lost_prof, reo_fixed = reo_fixed, reo_value = reo_value,
            C = C, reorganizations = total(reo))
end

# firm_stats(E): producing firms (Table 4)
function firm_stats(E; ev = events(E))
    prod = producing(E)
    M = sum(cont_mass(E)[prod])
    mass = cont_mass(E)[ev.s] .* ev.prob .* prod[ev.s]
    return (mass = M, employees = sum(cont_mass(E) .* E.SumPol[1:end-1, 10]) / M, entry = 100 * sum(entrants(E)[prod]) / M,
            default = 100 * sum(mass .* ev.pdef) / M, liquidation = 100 * sum(mass .* ev.pdef .* ev.liq) / M)
end

# debt_prices(E): for each borrowing state, the debt price at every tau, given the firm's choice of k' and b'
function debt_prices(E; ev = events(E))
    S, p = E.SumPol, E.params
    n = size(S, 1) - 1
    rows = [Int[] for _ in 1:n]
    for i in eachindex(ev.s)
        push!(rows[ev.s[i]], i)
    end
    Q = fill(NaN, n, length(tau_vec))
    for s in findall(continuing(E) .& (S[1:n, 4] .> 0))
        i = rows[s]
        w_reo, V_reo = ev.prob[i] .* ev.pdef[i] .* (1 .- ev.liq[i]), p.theta .* ev.V_reo[i]
        Q[s, :] = [fn_q(tau, S[s, 8], S[s, 14], S[s, 15], S[s, 4], p.beta, p.kappa, w_reo, V_reo) for tau in tau_vec]
    end
    return Q
end
