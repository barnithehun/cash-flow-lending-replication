########################## MODEL ##########################
# Parameters, grids and the solution of the firm's problem and the debt schedule at a given wage (Appendix B)

using LinearAlgebra, Statistics, SparseArrays, Distributions, QuantEcon

# Values that replace the defaults in parameters(), set by with_params: used by the calibration and the counterfactuals
const PARAM_OVERRIDE = Dict{Symbol, Float64}()
par(name, default) = get(PARAM_OVERRIDE, name, Float64(default))

# with_params: runs f() with vals in place of the defaults in parameters()
function with_params(f, vals)
    old = copy(PARAM_OVERRIDE)
    try
        for (name, v) in pairs(vals)
            PARAM_OVERRIDE[name] = v
        end
        return f()
    finally
        empty!(PARAM_OVERRIDE)
        merge!(PARAM_OVERRIDE, old)
    end
end

function parameters()
    # externally calibrated (Table 1)
    alpha   = par(:alpha, 1/3 * 0.85)       # capital elasticity
    nu      = par(:nu, 2/3 * 0.85)          # labor elasticity
    beta    = par(:beta, 0.96)              # discount factor, and the price of risk-free bonds
    delta   = par(:delta, 0.065)            # depreciation rate
    rho_e   = par(:rho_e, 0.969)            # persistence of ln(e)
    sigma_e = par(:sigma_e, 0.0876)         # s.d. of the shocks to ln(e)
    nul_e   = par(:nul_e, 0.55004440530223) # mean of ln(e), sets the units of output
    phi_a   = par(:phi_a, 0.4)              # resale value of assets
    kappa   = par(:kappa, 0.1)              # recovery of CF-based debt in liquidation, share of the resale value

    # internally calibrated (Table 1)
    pc       = par(:pc, 32.140843972136246)          # c, fixed cost of operation
    P_x      = par(:P_x, 0.012541525965491292)       # probability of the exogenous default shock
    zeta     = par(:zeta, 1265.828148874868)         # fixed cost of reorganization
    phi_c_hh = par(:phi_c_hh, 0.9329099849454083)    # 1 - phi_c, where phi_c is the variable cost of reorganization
    theta    = par(:theta, 0.2589853625304926)       # lender's share of the reorganized firm
    sigma_v  = par(:sigma_v, 1.073231063491026)      # s.d. of the court's valuation error

    # debt b' that separates small and large firms, matches the share of small firms in the data (USD 100 million)
    Fcut = par(:Fcut, 621.0169418915617)

    # counterfactuals
    zeta_s    = par(:zeta_s, zeta)          # fixed cost of reorganization for firms with debt below cap (Table 7)
    cap       = par(:cap, Fcut)
    phi_af    = par(:phi_af, phi_a)         # resale value to lenders, 0 in the CF-only economy (Table 5)
    perf_cred = par(:perf_cred, 0)          # 1 = no credit frictions: equity can be raised at zero cost (Figure 3)
    sigma_tau = par(:sigma_tau, 0)          # s.d. of the preference shocks over debt types (Appendix F.5)

    return (alpha = alpha, nu = nu, beta = beta, delta = delta, rho_e = rho_e, sigma_e = sigma_e, nul_e = nul_e, phi_a = phi_a,
            kappa = kappa, pc = pc, P_x = P_x, zeta = zeta, phi_c_hh = phi_c_hh, theta = theta, sigma_v = sigma_v, Fcut = Fcut,
            zeta_s = zeta_s, cap = cap, phi_af = phi_af, perf_cred = perf_cred, sigma_tau = sigma_tau)
end

# grid sizes: cash on hand x, productivity e, capital k and debt b
gridsize() = (x_size = 60, e_size = 30, k_size = 60, b_size = 60)

# CF reliance tau
const tau_vec = 0:0.05:1

# production, profits and cash on hand at wage w (equations 2, 3 and 4)
fn_L(k, e, w, p)    = (p.nu*e*k^p.alpha / w)^(1/(1-p.nu))
fn_Y(k, e, w, p)    = e*k^p.alpha*fn_L(k, e, w, p)^p.nu
fn_Pi(k, e, w, p)   = (1-p.nu)*fn_Y(k, e, w, p) - p.pc
fn_X(k, b, e, w, p) = fn_Pi(k, e, w, p) + (1-p.delta)*k - b

# probability of liquidation in default, given the value of the reorganized firm and capital (equation 14)
function fn_Gam(val, k, zeta, p)
    p.phi_c_hh*val <= 0 && return 1.0
    L = p.phi_a*(1-p.delta)*k + zeta
    L <= 0 && return 0.0
    return cdf(Normal(), log(L / (p.phi_c_hh*val)) / p.sigma_v)
end


####### PRODUCTIVITY PROCESS #######
# Tauchen's method on an equally spaced grid from -0.5 to 3 standard deviations around the mean of ln(e);
# firms with lower productivity do not operate
function productivity(N, p; lo = -0.5, hi = 3)
    rho, sigma, mu = p.rho_e, p.sigma_e, p.nul_e
    y = mu .+ sigma / sqrt(1 - rho^2) .* range(lo, hi, N)
    mids = (y[1:end-1] .+ y[2:end]) ./ 2
    P = reduce(vcat, (diff([0; cdf.(Normal((1 - rho) * mu + rho * yi, sigma), mids); 1])' for yi in y))
    return MarkovChain(P, collect(y))
end


####### POLICY FUNCTION ITERATION #######
# The transitions depend on the state only through e. Instead of the full transition matrix, Qtab stores where x'(k', b', e')
# falls on the x-grid: the closest grid point, its weight, and the second closest point (0 if x' is off the grid).

function landing(x, x_grid)
    x_close = argmin(abs.(x .- x_grid))
    if x < x_grid[end] && x > x_grid[1]
        x_far = x > x_grid[x_close] ? x_close + 1 : x_close - 1
        close_weight = abs(x - x_grid[x_far]) / (abs(x - x_grid[x_close]) + abs(x - x_grid[x_far]))
        return x_close, close_weight, x_far
    end
    return x_close, 1.0, 0
end

# Qv!: out[s, a] = E[v(s') | s, a]
function Qv!(out, Qtab, v)
    n, m = size(out)
    x_size, e_size = Qtab.x_size, Qtab.e_size

    # expected v over x' for each action and next productivity e'
    EV = zeros(e_size, m)
    for a_i in 1:m
        Qtab.reg_a[a_i] || continue
        for next_e_i in 1:e_size
            base = (next_e_i - 1) * x_size
            x_close, x_far = Qtab.x_close_ea[next_e_i, a_i], Qtab.x_far_ea[next_e_i, a_i]
            close_weight = Qtab.close_weight_ea[next_e_i, a_i]
            EV[next_e_i, a_i] = x_far == 0 ? v[x_close + base] :
                close_weight * v[x_close + base] + (1 - close_weight) * v[x_far + base]
        end
    end

    # expectation over e' given e, and the exogenous default
    EV_e = Qtab.e_ptrans * EV
    for a_i in 1:m, s_i in 1:n
        out[s_i, a_i] = s_i == n || !Qtab.reg_a[a_i] ? v[n] :
            (1 - Qtab.P_x) * EV_e[Qtab.e_of_s[s_i], a_i] + Qtab.P_x * v[n]
    end
    return out
end

# Q_sigma_mat: transition matrix under the policy sigma
function Q_sigma_mat(Qtab, sigma)
    n = length(sigma)
    x_size, e_size = Qtab.x_size, Qtab.e_size
    rows = Int[]; cols = Int[]; probs = Float64[]
    add!(s, s_next, prob) = (push!(rows, s); push!(cols, s_next); push!(probs, prob))
    for s_i in 1:n
        a_i = sigma[s_i]
        if s_i == n || !Qtab.reg_a[a_i]
            add!(s_i, n, 1.0)
        else
            add!(s_i, n, Qtab.P_x)
            for next_e_i in 1:e_size
                base = (next_e_i - 1) * x_size
                p_trans = Qtab.e_ptrans[Qtab.e_of_s[s_i], next_e_i] * (1 - Qtab.P_x)
                close_weight, x_far = Qtab.close_weight_ea[next_e_i, a_i], Qtab.x_far_ea[next_e_i, a_i]
                add!(s_i, Qtab.x_close_ea[next_e_i, a_i] + base, p_trans * close_weight)
                x_far == 0 || add!(s_i, x_far + base, p_trans * (1 - close_weight))
            end
        end
    end
    return sparse(rows, cols, probs, n, n)
end

# bellman!: policy improvement. Among equally good actions the firm takes the one with the lowest debt (b' runs slowest in a_vals)
function bellman!(vals, Tv, sigma, R, Qtab, v, beta; tie_tol = 1e-12)
    Qv!(vals, Qtab, v)
    vals .= R .+ beta .* vals
    n, m = size(vals)
    Tv .= vec(maximum(vals, dims = 2))
    fill!(sigma, 0)
    for a_i in 1:m, s_i in 1:n
        if sigma[s_i] == 0 && vals[s_i, a_i] >= Tv[s_i] - tie_tol * max(abs(Tv[s_i]), 1.0)
            sigma[s_i] = a_i
        end
    end
    return Tv, sigma
end

# PFI_solve: values v and policies sigma, starting from the values v_init
function PFI_solve(R, Qtab, beta; v_init = nothing, max_iter = 250)
    n = size(R, 1)
    vals = similar(R)
    v = v_init === nothing ? vec(maximum(R, dims = 2)) : v_init
    Tv = similar(v)
    sigma = zeros(Int, n)
    bellman!(vals, Tv, sigma, R, Qtab, v, beta)

    old_sigma = copy(sigma)
    for i in 1:max_iter
        R_sigma = [R[s_i, sigma[s_i]] for s_i in 1:n]
        v = (I - beta * Q_sigma_mat(Qtab, sigma)) \ R_sigma
        bellman!(vals, Tv, sigma, R, Qtab, v, beta)
        old_sigma == sigma && break
        copyto!(old_sigma, sigma)
    end
    return (v = v, sigma = sigma)
end


####### DEBT SCHEDULE #######
# fn_q: debt price at CF reliance tau (equation 11).
#   w_reo, V_reo: by next productivity e', the probability of default and reorganization, and theta * V(x'+b', e')
function fn_q(tau, pdef, gam, Pi_liq, next_b, beta, kappa, w_reo, V_reo)
    reo = 0.0
    @inbounds for i in eachindex(w_reo)
        reo += w_reo[i] * min(next_b, (1 - tau) * Pi_liq + tau * V_reo[i])
    end
    return (beta / next_b) * ((1 - pdef) * next_b + pdef * gam * min(next_b, ((1 - tau) * Pi_liq + tau * kappa * Pi_liq)) + reo)
end

# fn_Tau_Q: the CF reliance with the highest debt price. If the price is (nearly) the same for every tau, tau is the share of
# reorganization in the expected payoff in default (footnote in Section 3.2.1)
function fn_Tau_Q(pdef, gam, Pi_liq, Pi_reo, next_b, beta, kappa, w_reo, V_reo; tol = 0.001)
    q, q_min, tau = beta, beta, 0.0
    if next_b > 0
        q, q_min = -Inf, Inf
        for tau_i in tau_vec
            q_i = fn_q(tau_i, pdef, gam, Pi_liq, next_b, beta, kappa, w_reo, V_reo)
            if q_i > q
                q, tau = q_i, tau_i
            end
            q_min = min(q_min, q_i)
        end
    end
    if q - q_min <= tol
        reo, liq = (1 - gam) * Pi_reo, gam * Pi_liq
        share = reo + liq > 0 ? reo / (reo + liq) : 0.0
        tau = tau_vec[argmin(abs.(tau_vec .- share))]
    end
    return q, tau
end

# fn_Tau_Q_pref: averages of q and tau over the preference shocks of Appendix F.5, xi ~ N(0, sigma_tau^2).
# The price is concave in tau, so the firm goes beyond tau_i when q'(tau_i) + xi > 0, with probability Phi(q'(tau_i) / sigma_tau)
function fn_Tau_Q_pref(pdef, gam, Pi_liq, next_b, beta, kappa, w_reo, V_reo, sigma_tau)
    next_b == 0 && return beta, 0.5
    q_old = fn_q(tau_vec[1], pdef, gam, Pi_liq, next_b, beta, kappa, w_reo, V_reo)
    q, tau, slope = q_old, 0.0, Inf
    for i in 2:length(tau_vec)
        q_i = fn_q(tau_vec[i], pdef, gam, Pi_liq, next_b, beta, kappa, w_reo, V_reo)
        d_tau, d_q = tau_vec[i] - tau_vec[i-1], q_i - q_old
        slope = min(slope, d_q / d_tau)
        prob = cdf(Normal(), slope / sigma_tau)
        tau += d_tau * prob
        q   += d_q * prob
        q_old = q_i
    end
    return q, tau
end


####### FIRM OPTIM #######
# Solves the firm's problem and the debt schedule at the given wage. Returns
#   SumPol   one row for each state (x, e), x runs fastest; the last row is default. Columns:
#            1 x, 2 e, 3 k', 4 b', 5 x' at the same e, 6 exit, 7 default, 8 probability of default, 9 q, 10 labor, 11 output,
#            12 profit, 13 dividends, 14 gamma, 15 Pi_l, 16 Pi_r, 17 tau, 18 value
#   e_chain  the productivity process
#   Fmat     Fmat[s', s] = probability that a firm in state s operates in state s' next period
#   iter     the number of iterations on the debt schedule
function FirmOptim(wage)

    p = parameters()
    x_size, e_size, k_size, b_size = gridsize()
    beta = p.beta

    # productivity
    e_chain = productivity(e_size, p)
    e_vals = exp.(e_chain.state_values)
    e_ptrans = e_chain.p

    # log-grids for capital and debt; one third of the x-grid is negative
    k_grid = [0; exp.(range(log(10), log(10^5), k_size-1))]
    b_grid = [0; exp.(range(log(10), log(10^5), b_size-1))]
    x_low  = fn_X(k_grid[1], b_grid[end], e_vals[1], wage, p)
    x_high = fn_X(k_grid[end], b_grid[1], e_vals[end], wage, p)
    x_grid_low  = sort(-exp.(range(log(10), log(-x_low), div(x_size, 3)))[2:end])
    x_grid_high = exp.(range(log(10), log(x_high), x_size - length(x_grid_low) - 1))
    x_grid = [x_grid_low; 0; x_grid_high]

    # states (x, e), and default as the last state
    n = x_size * e_size + 1
    s_vals = [gridmake(x_grid, e_vals); [0 0]]
    e_of_s = [repeat(1:e_size, inner = x_size); 1]

    # actions (k', b'), and default and exit as the last two actions
    m = k_size * b_size + 2
    a_vals = [gridmake(k_grid, b_grid); [0 0]; [0 0]]
    a_def, a_exit = m - 1, m
    reg_a = [trues(m-2); false; false]
    k_of_a = [repeat(1:k_size, outer = b_size); 1; 1]        # index of the action with the same k' and b' = 0

    # where x'(k', b', e') falls on the x-grid
    x_close_ea = zeros(Int, e_size, m)
    x_far_ea = zeros(Int, e_size, m)
    close_weight_ea = ones(e_size, m)
    # for the interpolation of values: the state at or below x', the weight of the next one, and whether x' is inside the grid
    x_lo_ea = zeros(Int, e_size, m)
    t_ea = zeros(e_size, m)
    interp_ea = falses(e_size, m)
    for a_i in 1:m, next_e_i in 1:e_size
        x_next = fn_X(a_vals[a_i, 1], a_vals[a_i, 2], e_vals[next_e_i], wage, p)
        if reg_a[a_i]
            x_close_ea[next_e_i, a_i], close_weight_ea[next_e_i, a_i], x_far_ea[next_e_i, a_i] = landing(x_next, x_grid)
        end
        base = (next_e_i - 1) * x_size
        j = searchsortedlast(x_grid, x_next)
        if 1 <= j < x_size
            t_ea[next_e_i, a_i] = (x_next - x_grid[j]) / (x_grid[j+1] - x_grid[j])
            x_lo_ea[next_e_i, a_i] = j + base
            interp_ea[next_e_i, a_i] = true
        else
            x_lo_ea[next_e_i, a_i] = (j <= 0 ? 1 : x_size) + base
        end
    end
    Qtab = (x_size = x_size, e_size = e_size, e_ptrans = e_ptrans, e_of_s = e_of_s, P_x = p.P_x, reg_a = reg_a,
            x_close_ea = x_close_ea, x_far_ea = x_far_ea, close_weight_ea = close_weight_ea)

    SumPol = zeros(n, 18)
    pdef_ea, q_ea, tau_ea = zeros(e_size, m), zeros(e_size, m), zeros(e_size, m)
    gam_ea, Pi_liq_ea, Pi_reo_ea = zeros(e_size, m), zeros(e_size, m), zeros(e_size, m)
    w_reo, V_reo = zeros(e_size), zeros(e_size)
    old = zeros(n, 4)              # k', b', default and q in the previous iteration
    new = fill(1.0, n, 4)
    Values, policies = Float64[], Int[]
    iter = 0

    # iterate until k', b' and default are unchanged and q changes by less than 1e-10
    while !(old[:, 1:3] == new[:, 1:3] && maximum(abs.(new[:, 4] .- old[:, 4])) <= 1e-10)
        iter += 1
        if iter >= 25
            println("FirmOptim: no convergence after $iter iterations")
            break
        end
        old = new

        ####### 1. Firm's problem given q #######
        # payoffs: dividends, x for exit; default is dominated by any other feasible action
        R = fill(-Inf, n, m)
        for a_i in 1:m-2, s_i in 1:n-1
            d = s_vals[s_i, 1] - a_vals[a_i, 1] + q_ea[e_of_s[s_i], a_i] * a_vals[a_i, 2]
            (d >= 0 || p.perf_cred == 1) && (R[s_i, a_i] = d)
        end
        R[n, 1:m-2] .= 0
        R[:, a_def] .= -5
        R[:, a_exit] .= s_vals[:, 1]

        # start from the previous values, except without credit frictions, where some debt choices are equivalent
        results = PFI_solve(R, Qtab, beta; v_init = p.perf_cred == 1 || isempty(Values) ? nothing : Values)
        Values, policies = results.v, results.sigma

        for s_i in 1:n
            x, e = s_vals[s_i, 1], s_vals[s_i, 2]
            pol, e_i = policies[s_i], e_of_s[s_i]
            k, b = a_vals[pol, 1], a_vals[pol, 2]
            def, exit = pol == a_def, pol == a_exit
            q, tau, gam, pdef, Pi_liq, Pi_reo = def || exit ? (0.0, 0.0, 0.0, 0.0, 0.0, 0.0) :
                (q_ea[e_i, pol], tau_ea[e_i, pol], gam_ea[e_i, pol], pdef_ea[e_i, pol], Pi_liq_ea[e_i, pol], Pi_reo_ea[e_i, pol])
            d = def ? 0 : x - k + q * b
            SumPol[s_i, :] .= [x, e, k, b, fn_X(k, b, e, wage, p), exit, def, pdef, q, fn_L(k, e, wage, p), fn_Y(k, e, wage, p),
                               fn_Pi(k, e, wage, p), d, gam, Pi_liq, Pi_reo, tau, Values[s_i]]
        end

        ####### 2. Default, liquidation, lender's payoffs and q for each (e, k', b') #######
        for e_i in 1:e_size, a_i in 1:m
            next_k, next_b = a_vals[a_i, 1], a_vals[a_i, 2]
            zeta = next_b >= p.cap ? p.zeta : p.zeta_s
            Pi_liq = p.phi_af*(1-p.delta)*next_k
            a0 = k_of_a[a_i]                    # x' of this action is x'+b', cash on hand before debt repayment

            pdef_endo, liqD, reoD, reoV = 0.0, 0.0, 0.0, 0.0
            for next_e_i in 1:e_size
                p_trans = e_ptrans[e_i, next_e_i]

                # default by choice at x'
                xe = x_lo_ea[next_e_i, a_i]
                if interp_ea[next_e_i, a_i]
                    t = t_ea[next_e_i, a_i]
                    next_def = (1 - t) * (policies[xe] == a_def) + t * (policies[xe+1] == a_def)
                else
                    next_def = Float64(policies[xe] == a_def)
                end

                # value of the reorganized firm at x'+b', and the court's decision
                xg = x_lo_ea[next_e_i, a0]
                val_reo = interp_ea[next_e_i, a0] ?
                    (1 - t_ea[next_e_i, a0]) * Values[xg] + t_ea[next_e_i, a0] * Values[xg+1] : Values[xg]
                liq = fn_Gam(val_reo, next_k, zeta, p)

                p_d = p_trans * (next_def + (1 - next_def) * p.P_x)
                pdef_endo += p_trans * next_def
                liqD += p_d * liq
                reoD += p_d * (1 - liq)
                reoV += p_d * (1 - liq) * p.theta * val_reo
                w_reo[next_e_i], V_reo[next_e_i] = p_d * (1 - liq), p.theta * val_reo
            end

            pdef   = pdef_endo + p.P_x - pdef_endo * p.P_x           # equation 12
            gam    = pdef > 0 ? liqD / pdef : 0.0                    # conditional on default
            Pi_reo = reoD > 0 ? reoV / reoD : 0.0
            q, tau = p.sigma_tau > 0 ? fn_Tau_Q_pref(pdef, gam, Pi_liq, next_b, beta, p.kappa, w_reo, V_reo, p.sigma_tau) :
                                       fn_Tau_Q(pdef, gam, Pi_liq, Pi_reo, next_b, beta, p.kappa, w_reo, V_reo)

            pdef_ea[e_i, a_i], q_ea[e_i, a_i], tau_ea[e_i, a_i] = pdef, q, tau
            gam_ea[e_i, a_i], Pi_liq_ea[e_i, a_i], Pi_reo_ea[e_i, a_i] = gam, Pi_liq, Pi_reo
        end
        new = SumPol[:, [3, 4, 7, 9]]
    end
    println("FirmOptim: wage ", wage, ", ", iter, " iterations")

    ####### Law of motion of incumbents (Appendix A.4) #######
    # A firm at x' repays and stays there, or defaults; a defaulting firm exits, or is reorganized and continues at x'+b'.
    # Firms that exit or default at the state itself do not operate, so their columns stay empty.
    Fmat = zeros(n-1, n-1)
    for s_i in 1:n-1
        (SumPol[s_i, 6] == 1 || SumPol[s_i, 7] == 1) && continue
        next_k, next_b, e_i = SumPol[s_i, 3], SumPol[s_i, 4], e_of_s[s_i]
        zeta = next_b >= p.cap ? p.zeta : p.zeta_s
        a0 = findfirst(==(next_k), k_grid)
        for next_e_i in 1:e_size
            base = (next_e_i - 1) * x_size
            xg = x_lo_ea[next_e_i, a0]
            val_reo = interp_ea[next_e_i, a0] ?
                (1 - t_ea[next_e_i, a0]) * Values[xg] + t_ea[next_e_i, a0] * Values[xg+1] : Values[xg]
            liq = fn_Gam(val_reo, next_k, zeta, p)

            r_close, r_weight, r_far = landing(fn_X(next_k, 0, e_vals[next_e_i], wage, p), x_grid)
            x_close, x_weight, x_far = landing(fn_X(next_k, next_b, e_vals[next_e_i], wage, p), x_grid)
            for (x_i, weight) in ((x_close, x_weight), (x_far, 1 - x_weight))
                x_i == 0 && continue
                next_def = SumPol[x_i + base, 7]
                p_def = next_def + (1 - next_def) * p.P_x
                mass = e_ptrans[e_i, next_e_i] * weight
                Fmat[x_i + base, s_i] += mass * (1 - p_def)
                Fmat[r_close + base, s_i] += mass * p_def * (1 - liq) * r_weight
                r_far == 0 || (Fmat[r_far + base, s_i] += mass * p_def * (1 - liq) * (1 - r_weight))
            end
        end
    end

    return SumPol, e_chain, Fmat, iter
end
