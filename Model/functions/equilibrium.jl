########################## EQUILIBRIUM ##########################
# Entry, the stationary distribution, model moments, and the general equilibrium wage

####### Entry #######
# Potential entrants draw e from the stationary distribution of the productivity process and start with x = 0.
# Returns the expected value of a draw (equation 10) and the distribution of draws over the states
function EntryValue(SumPol, e_chain)
    e_entry = sum(stationary_distributions(e_chain))
    x_entry = Float64.(SumPol[1:gridsize().x_size, 1] .== 0)
    f0 = kron(e_entry, x_entry)
    return parameters().beta * dot(f0, SumPol[1:end-1, 18]), f0
end

####### Stationary distribution #######
# mu: mass of firms by state (x, e), incumbents that exit in the period included; m: mass of potential entrants.
# m is set so that labor demand equals the labor supply Ns
function stat_dist(SumPol, Fmat, f0; Ns = 10000)
    stays = (SumPol[1:end-1, 6] .== 0) .& (SumPol[1:end-1, 7] .== 0)
    mu = (I - Fmat) \ (stays .* f0)
    m = Ns / dot(SumPol[1:end-1, 10], mu)
    return m .* mu, m
end

####### Moments #######
# Averages over the firms in sel, weighted by mu. The interest rate and debt to collateral leave out firms that borrow at
# rates above 100% (q < 0.5), and debt to collateral leaves out ratios above 3, as in the data
function averages(SumPol, mu, sel)
    S = SumPol[1:end-1, :]
    k, b, pdef, q, gam, tau = (S[:, j] for j in (3, 4, 8, 9, 14, 17))
    d2c = b ./ max.(k, eps())
    avg(v, keep) = sum(mu[keep] .* v[keep]) / sum(mu[keep])
    return (d2c     = avg(d2c, sel .& (k .> 0) .& (q .>= 0.5) .& (d2c .<= 3)),
            rate    = avg(100 .* (1 ./ q .- 1), sel .& (b .> 0) .& (q .>= 0.5)),
            liqprob = avg(gam, sel .& (b .> 0) .& (pdef .> 0)),
            CFrel   = avg(tau, sel .& (b .> 0)),
            CFshare = sum((mu .* b .* tau)[sel]) / sum((mu .* b)[sel]))
end

# all firms, small and large borrowers, and the share of small borrowers
function moments(SumPol, mu; Fcut = parameters().Fcut)
    b = SumPol[1:end-1, 4]
    small, large = (b .> 0) .& (b .< Fcut), b .>= Fcut
    return (all = averages(SumPol, mu, trues(length(b))), small = averages(SumPol, mu, small), large = averages(SumPol, mu, large),
            share_small = sum(mu[small]) / sum(mu[b .> 0]))
end

####### Equilibrium #######
# solve_eq: solves the model at a given wage, with vals in place of the defaults in parameters()
function solve_eq(vals = NamedTuple(); wage = 1.0)
    return with_params(vals) do
        SumPol, e_chain, Fmat, iter = FirmOptim(wage)
        c_e, f0 = EntryValue(SumPol, e_chain)
        mu, m = stat_dist(SumPol, Fmat, f0)
        S = SumPol[1:end-1, :]
        (params = parameters(), wage = wage, c_e = c_e, SumPol = SumPol, e_chain = e_chain, f0 = f0, mu = mu, m = m,
         mom = moments(SumPol, mu), YtoL = dot(mu, S[:, 11]) / dot(mu, S[:, 10]), KtoL = dot(mu, S[:, 3]) / dot(mu, S[:, 10]),
         iterations = iter)
    end
end

# ge_eq: the equilibrium with vals at the wage where the entry value equals the entry cost c_e, found by bisection
function ge_eq(vals, c_e; bracket = (0.9, 1.3), wage_tol = 1e-6)
    gap(w) = with_params(vals) do
        SumPol, e_chain, _ = FirmOptim(w)
        EntryValue(SumPol, e_chain)[1] - c_e
    end

    lo, hi = bracket
    g_lo, g_hi = gap(lo), gap(hi)
    sign(g_lo) == sign(g_hi) && error("the wage bracket $bracket does not contain the equilibrium wage")
    while hi - lo > wage_tol
        mid = (lo + hi) / 2
        g_mid = gap(mid)
        if sign(g_mid) == sign(g_lo)
            lo, g_lo = mid, g_mid
        else
            hi, g_hi = mid, g_mid
        end
    end
    eq = solve_eq(vals; wage = abs(g_lo) <= abs(g_hi) ? lo : hi)
    println("Equilibrium wage ", eq.wage, ", entry value minus entry cost: ", eq.c_e - c_e)
    return eq
end
