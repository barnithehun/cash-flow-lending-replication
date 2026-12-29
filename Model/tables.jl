########################## TABLES ##########################
# Tables 1 to 7, F.1 to F.3 and the model numbers quoted in the text, from the solutions in output/equilibria/.
# The numbers in the text are saved at the end of figures.jl, which adds those of Appendix F.4

using CSV, DataFrames

p = parameters()
Base_, Reform, Reform10, NoFriction = load_eq("base"), load_eq("reform"), load_eq("reform10"), load_eq("no_friction")
pct(new, old) = 100 * (new / old - 1)
usd_m(b) = b / p.Fcut * 100                     # model units to USD million

save_table(name, df) = (CSV.write(joinpath("output", name * ".csv"), df); println("\n", name); show(stdout, df; allrows = true, allcols = true); println())
numbers = DataFrame(section = String[], number = String[], value = Float64[])
in_text(section, what, value) = push!(numbers, (section, what, value))

data = CSV.read("../Data/output/calib_targets.csv", DataFrame)
data_moment(m, g) = data[findfirst(==(m), data.moment), g]

wmean(v, w, keep = trues(length(v))) = sum(w[keep] .* v[keep]) / sum(w[keep])


####### Table 1: parameters #######
save_table("Table_1", DataFrame(
    parameter = ["c_e", "alpha", "nu", "beta", "delta", "rho", "sigma_e", "phi_a", "kappa", "phi_c", "zeta", "theta", "P_x", "c", "sigma_v"],
    description = ["Entry cost", "Capital share", "Labor share", "Discount rate", "Depreciation rate", "Productivity shock persistence",
                   "Productivity shock SD", "Resale value of assets", "Unsecured discount", "Variable cost of reorganization",
                   "Fixed cost of reorganization", "Lender's payoff in reorganization", "Exog. prob. of fin. distress",
                   "Fixed cost of operation", "Valuation noise in bankruptcy"],
    value = [Base_.c_e, p.alpha, p.nu, p.beta, p.delta, p.rho_e, p.sigma_e, p.phi_a, p.kappa, 1 - p.phi_c_hh, p.zeta, p.theta, p.P_x, p.pc, p.sigma_v]))


####### Table 2: data moments and model counterparts #######
MOMENTS = ["Debt to collateral" => :d2c, "Interest rate" => :rate, "Liquidation prob." => :liqprob, "CF reliance" => :CFrel,
           "CF-based to total debt" => :CFshare]
m = Base_.mom
gap = data_moment("Liquidation prob.", :small) - data_moment("Liquidation prob.", :large)
save_table("Table_2", vcat(
    DataFrame([(moment = name, firms = g, data = data_moment(name, Symbol(g)), model = m[Symbol(g)][key])
               for g in ("all", "small", "large") for (name, key) in MOMENTS]),
    DataFrame(moment = "Liquidation prob., small - large", firms = "all", data = gap, model = m.small.liqprob - m.large.liqprob),
    DataFrame(moment = "Share of small firms", firms = "all", data = data_moment("Share of small firms", :all), model = m.share_small)))


####### Table 3: small and large firms #######
save_table("Table_3", DataFrame([(moment = name, baseline_small = Base_.mom.small[key], baseline_large = Base_.mom.large[key],
                                  reform_small = Reform.mom.small[key], reform_large = Reform.mom.large[key])
                                 for (name, key) in MOMENTS]))


####### Table 4: general equilibrium effects #######
function aggregates(E)
    ev = events(E)
    r, f = resources(E; ev = ev), firm_stats(E; ev = ev)
    return (r..., f..., YtoL = E.YtoL, KtoL = E.KtoL, liqprob = 100 * E.mom.all.liqprob)
end
A, AR = aggregates(Base_), aggregates(Reform)
save_table("Table_4", DataFrame([(moment = name, baseline = A[key], reform = AR[key], change = in_pp ? AR[key] - A[key] : pct(AR[key], A[key]))
    for (name, key, in_pp) in (("Output (Y)", :Y, false), ("Investment (I)", :I, false), ("Consumption (C)", :C, false),
                               ("Productivity (Y/L)", :YtoL, false), ("Capital Intensity (K/L)", :KtoL, false),
                               ("Total Firm Mass", :mass, false), ("Mean Employees", :employees, false), ("Entry Rate = Exit Rate (%)", :entry, true),
                               ("Default Rate (%)", :default, true), ("Liquidation Rate (%)", :liquidation, true))]))


####### Table 5: only asset-based and only CF-based debt #######
effects(a, b) = [b.liqprob - a.liqprob, pct(b.YtoL, a.YtoL), pct(b.mass, a.mass), pct(b.employees, a.employees), pct(b.KtoL, a.KtoL)]
save_table("Table_5", DataFrame(
    moment = ["Pr. Liquidation (pp)", "Productivity (Y/L) (%)", "Total firm mass (%)", "Mean employees (%)", "Capital Int. (K/L) (%)"],
    both = effects(A, AR), only_AB = effects(aggregates(load_eq("AB_base")), aggregates(load_eq("AB_reform"))),
    only_CF = effects(aggregates(load_eq("CF_base")), aggregates(load_eq("CF_reform")))))


####### Table 6: decomposition of the change in Y/L #######
x_size, e_size, _, _ = gridsize()
by_e(v) = vec(sum(reshape(v, x_size, e_size), dims = 1))          # sum over cash on hand, by productivity state
e_vals = exp.(Base_.e_chain.state_values)
s = p.alpha + p.nu

function tfp(E)
    k, l, y = (dot(E.mu, E.SumPol[1:end-1, j]) for j in (3, 10, 11))
    mu_e = by_e(E.mu)
    M = sum(mu_e)
    Z = sum(mu_e ./ M .* e_vals .^ (1 / (1 - s)))
    Omega = y / (k^p.alpha * l^p.nu) / (M * Z)^(1 - s)
    return (YL = log(y / l), KY = log(k / y), KL = log(k / l), M = log(M), Z = log(Z), Omega = log(Omega))
end
T, TR = tfp(Base_), tfp(Reform)
log_points = 100 .* [TR.YL - T.YL, p.alpha / (1 - p.alpha) * (TR.KY - T.KY), (1 - s) / (1 - p.alpha) * (TR.M - T.M),
                     (1 - s) / (1 - p.alpha) * (TR.Z - T.Z), 1 / (1 - p.alpha) * (TR.Omega - T.Omega)]
save_table("Table_6", DataFrame(component = ["Output per worker, Y/L", "Capital deepening, K/Y", "Mass effect", "Composition effect, Z", "Policy margin, Omega"],
                                log_points = log_points, share = log_points ./ log_points[1]))


####### Table 7: targeted and universal cuts to 0.62 zeta #######
b_base, c_base = Base_.SumPol[1:end-1, 4], cont_mass(Base_)
gains(name) = (E = load_eq(name); (YL = pct(E.wage, Base_.wage), C = pct(resources(E).C, A.C)))
U = gains("universal")
eligible(cap) = 100 * sum(c_base[0 .< b_base .< cap]) / sum(c_base[b_base .> 0])
save_table("Table_7", DataFrame([(policy = name, eligible = share, YL = g.YL, C = g.C, YL_share = 100 * g.YL / U.YL, C_share = 100 * g.C / U.C)
    for (name, share, g) in ([("Debt below USD $(cap)m", eligible(cap / 100 * p.Fcut), gains("targeted_$cap")) for cap in (50, 75, 150)]...,
                             ("Universal: all firms", 100.0, U))]))


####### Table F.1: the resource constraint #######
save_table("Table_F1", DataFrame([(component = name, baseline = A[key], reform = AR[key], contribution = sgn * 100 * (AR[key] - A[key]) / A.C)
    for (name, key, sgn) in (("Output, Y", :Y, 1), ("Net investment, I", :I, -1), ("Fixed operating costs", :op_costs, -1), ("Entry costs", :entry_costs, -1),
                             ("Profits lost in liquidation", :lost_profits, -1), ("Reorganization, fixed cost", :reo_fixed, -1),
                             ("Reorganization, value lost in court", :reo_value, -1), ("Consumption, C", :C, 1))]))


####### Table F.2: capital by productivity #######
# groups with equal shares of the baseline's producing firms; the efficient allocation is that of Appendix A.1
k_share(E) = (k = by_e(E.mu .* E.SumPol[1:end-1, 3]); 100 .* k ./ sum(k))
k_eff = sum(stationary_distributions(Base_.e_chain)) .* e_vals .^ (1 / (1 - s))
k_eff = 100 .* k_eff ./ sum(k_eff)
prod_e = by_e(cont_mass(Base_) .* producing(Base_)) ./ sum(cont_mass(Base_)[producing(Base_)])
function capital_groups(n_groups)
    group = clamp.(ceil.(Int, n_groups .* (cumsum(prod_e) .- prod_e ./ 2)), 1, n_groups)
    return DataFrame([(group = g, firms = 100 * sum(prod_e[group .== g]), efficient = sum(k_eff[group .== g]), baseline = sum(k_share(Base_)[group .== g]),
                       reform = sum(k_share(Reform)[group .== g]), reform10 = sum(k_share(Reform10)[group .== g])) for g in 1:n_groups])
end
quintiles = capital_groups(5)
save_table("Table_F2", quintiles)


####### Table F.3: idiosyncratic preferences over debt types #######
Pref, PrefReform = load_eq("pref_base"), load_eq("pref_reform")
P, PR = aggregates(Pref), aggregates(PrefReform)
pp = Pref.params
save_table("Table_F3_parameters", DataFrame(parameter = ["phi_c", "zeta", "theta", "P_x", "c", "sigma_v", "sigma_tau"],
    baseline = [1 - p.phi_c_hh, p.zeta, p.theta, p.P_x, p.pc, p.sigma_v, NaN],
    preferences = [1 - pp.phi_c_hh, pp.zeta, pp.theta, pp.P_x, pp.pc, pp.sigma_v, pp.sigma_tau]))
save_table("Table_F3_fit", DataFrame([(moment = name, firms = g, data = data_moment(name, Symbol(g)), baseline = m[Symbol(g)][key], preferences = Pref.mom[Symbol(g)][key])
    for (name, key) in MOMENTS for g in ("all", "small", "large")]))
reform_effects(E, R, a, b) = [pct(b.YtoL, a.YtoL), pct(b.C, a.C), pct(b.KtoL, a.KtoL), pct(b.mass, a.mass), b.liqprob - a.liqprob, E.mom.small.CFrel, R.mom.small.CFrel]
save_table("Table_F3_reform", DataFrame(effect = ["Y/L (%)", "C (%)", "K/L (%)", "Firm mass (%)", "Pr. Liquidation (pp)", "CF reliance, small firms, before", "CF reliance, small firms, after"],
    baseline = reform_effects(Base_, Reform, A, AR), preferences = reform_effects(Pref, PrefReform, P, PR)))


####### Numbers in the text #######
ev, evR = events(Base_), events(Reform)
S, SR = Base_.SumPol[1:end-1, :], Reform.SumPol[1:end-1, :]
borrower(S) = S[:, 4] .> 0
is_small(S) = 0 .< S[:, 4] .< p.Fcut
rates(S) = 100 .* (1 ./ S[:, 9] .- 1)

# Section 3.2.1: small firms whose debt price is nearly the same for every tau
Q = debt_prices(Base_; ev = ev)
indifferent = [maximum(q) - minimum(q) <= 0.001 for q in eachrow(Q)]
in_text("3.2.1", "Small firms with (nearly) the same debt price for every tau, %", 100 * wmean(indifferent, c_base, is_small(S) .& (c_base .> 0)))

# Section 4: the size of the fixed cost of reorganization
mass = c_base[ev.s] .* ev.prob .* (ev.k .> 0)
reorganized = mass .* ev.pdef .* (1 .- ev.liq)
in_text("4", "Fixed cost of reorganization, years of the average firm's wage bill", p.zeta / (Base_.wage * wmean(ev.lab, mass)))
in_text("4", "Fixed cost of reorganization, % of the average firm's going-concern value", 100 * p.zeta / wmean(ev.V_reo, mass))
in_text("4", "Fixed cost of reorganization, % of reorganized firms' average capital", 100 * p.zeta / wmean(ev.k, reorganized))
in_text("4", "Fixed cost of reorganization, % of reorganized firms' average going-concern value", 100 * p.zeta / wmean(ev.V_reo, reorganized))
in_text("4", "Average credit spread, model, pp", m.all.rate - 100 * (1 / p.beta - 1))
in_text("4", "Average credit spread, data, pp", data_moment("Credit spread", :all))
in_text("4", "Risk-free interest rate, %", 100 * (1 / p.beta - 1))

# Section 4: change in the targeted moments when a parameter is 10% higher, and with other values of kappa (wage of the baseline)
target_values(E) = [E.mom.all.d2c, E.mom.all.rate, E.mom.all.liqprob, E.mom.small.liqprob - E.mom.large.liqprob, E.mom.all.CFrel, E.mom.all.CFshare]
save_table("identification", DataFrame([(name = name, NamedTuple{(:d2c, :rate, :liqprob, :liq_gap, :CFrel, :CFshare)}(Tuple(target_values(load_eq(name)) .- target_values(Base_)))...)
    for name in ("plus10_phi_c", "plus10_zeta", "plus10_theta", "plus10_P_x", "plus10_pc", "plus10_sigma_v", "kappa_0", "kappa_0.2")]))

# Section 5.1
in_text("5.1", "Average liquidation probability, baseline, %", 100 * m.all.liqprob)
in_text("5.1", "Average liquidation probability, reform, %", 100 * Reform.mom.all.liqprob)
in_text("5.1", "Lowest debt of a borrower, baseline, USD million", minimum(usd_m.(S[(c_base .> 0) .& borrower(S), 4])))
both = borrower(S) .& borrower(SR) .& (S[:, 9] .>= 0.5) .& (SR[:, 9] .>= 0.5) .& is_small(S)
in_text("5.1", "Interest rate of small firms that borrow before and after the reform, baseline distribution: baseline, %", wmean(rates(S), c_base, both))
in_text("5.1", "Interest rate of small firms that borrow before and after the reform, baseline distribution: reform, %", wmean(rates(SR), c_base, both))
in_text("5.1", "Potential entrants that start producing, baseline, %", 100 * sum(entrants(Base_)[producing(Base_)]) / Base_.m)
in_text("5.1", "Potential entrants that start producing, reform, %", 100 * sum(entrants(Reform)[producing(Reform)]) / Reform.m)
in_text("5.1", "Y/L without credit frictions, % change", pct(NoFriction.wage, Base_.wage))
in_text("5.1", "Output gain, % of baseline consumption", 100 * (AR.Y - A.Y) / A.C)
in_text("5.1", "Entry costs saved, % of baseline consumption", 100 * (A.entry_costs - AR.entry_costs) / A.C)
in_text("5.1", "Share of the output gain absorbed by investment and fixed operating costs, %", 100 * (AR.I - A.I + AR.op_costs - A.op_costs) / (AR.Y - A.Y))
in_text("5.1", "Fixed cost saved per reorganization times reorganizations after the reform, % of baseline consumption", 100 * p.zeta / 2 * AR.reorganizations / A.C)
in_text("5.1", "Fall in total spending on the fixed cost of reorganization, % of baseline consumption", 100 * (A.reo_fixed - AR.reo_fixed) / A.C)

# Section 5.2
in_text("5.2", "Capital deepening measured by K/L, log points", 100 * p.alpha * (TR.KL - T.KL))
in_text("5.2", "Firm mass, baseline relative to the economy without credit frictions", sum(Base_.mu) / sum(NoFriction.mu))
terciles = capital_groups(3)
for g in (:baseline, :reform10, :efficient)
    in_text("5.2", "Capital share of the middle third of firms by productivity, $g, %", terciles[2, g])
end

# Section 6
targeted = load_eq("targeted_fixed_wage")
in_text("6", "Fall in small firms' liquidation probability with 0.62 zeta, pp", 100 * (m.small.liqprob - moments(targeted.SumPol, Base_.mu).small.liqprob))
in_text("6", "Fall in small firms' liquidation probability with 0.62 zeta and the new firm distribution, pp", 100 * (m.small.liqprob - targeted.mom.small.liqprob))
theta_cuts = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5]
theta_eq(prefix, t) = t == 1 ? (prefix == "theta" ? Base_ : Reform) : load_eq("$(prefix)_$t")
theta_sweep = DataFrame([(theta = t, reform_YL = pct(theta_eq("reform_theta", t).wage, Base_.wage), reform_C = pct(resources(theta_eq("reform_theta", t)).C, A.C),
                          alone_YL = pct(theta_eq("theta", t).wage, Base_.wage), alone_C = pct(resources(theta_eq("theta", t)).C, A.C)) for t in theta_cuts])
save_table("Figure_4_data", theta_sweep)
i = findfirst(<(0), theta_sweep.reform_YL)
g = theta_sweep.reform_YL
theta_zero = theta_cuts[i-1] + (theta_cuts[i] - theta_cuts[i-1]) * g[i-1] / (g[i-1] - g[i])
in_text("6", "Cut in theta at which the gain in Y/L is lost, %", 100 * (1 - theta_zero))
in_text("6", "Consumption gain of the reform with a 50% lower theta, %", theta_sweep.reform_C[end])

# Appendix B: iterations until the debt schedule converges, over all solutions
iterations = [load_eq(first(split(f, ".jls"))).iterations for f in readdir("output/equilibria")]
in_text("B", "Iterations until convergence, median", median(iterations))
in_text("B", "Solutions that converge in 8 to 11 iterations, %", 100 * mean(8 .<= iterations .<= 11))

# Appendix F.2 and F.3
in_text("F.2", "Capital share of the top quintile, baseline, %", quintiles.baseline[5])
in_text("F.2", "Capital share of the top quintile, efficient, %", quintiles.efficient[5])
in_text("F.2", "Change in the capital share of the top quintile, reform, pp", quintiles.reform[5] - quintiles.baseline[5])
in_text("F.2", "Change in the capital share of the top quintile, larger reform, pp", quintiles.reform10[5] - quintiles.baseline[5])
for (name, E, e) in (("baseline", Base_, ev), ("reform", Reform, evR))
    w = cont_mass(E)[e.s] .* e.prob .* (e.k .> 0)
    in_text("F.3", "Defaults of producing firms that end in liquidation, $name, %", 100 * wmean(e.liq, w .* e.pdef))
    in_text("F.3", "Defaults after the exogenous shock that end in liquidation, $name, %", 100 * wmean(e.liq, w .* (e.pdef .- e.chosen)))
end

# Appendix F.5
QP = debt_prices(Pref)
SP = Pref.SumPol[1:end-1, :]
on = borrower(SP) .& continuing(Pref) .& (SP[:, 9] .>= 0.5)
in_text("F.5", "S.d. of the preference shocks, basis points", 1e4 * pp.sigma_tau)
in_text("F.5", "Average cost of the preference shocks, basis points", 1e4 * wmean(vec(maximum(QP, dims = 2)) .- SP[:, 9], cont_mass(Pref), on))

