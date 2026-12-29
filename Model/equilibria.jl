########################## EQUILIBRIA ##########################
# All model solutions behind the tables and figures. Each one is saved in output/equilibria/<name>.jls, and is solved again only
# if its file does not exist. With several Julia processes (julia -p N) they are solved in parallel.

using Serialization

####### Recalibrated models (calibration.jl) #######
# only asset-based debt: the lender gets nothing in reorganization
const AB_VALS = (pc = 40.93876846748317, P_x = 0.046183021090003676, zeta = 1406.4460814979923, theta = 0.0)
# only CF-based debt: the lender gets nothing in liquidation
const CF_VALS = (pc = 32.844153263441655, P_x = 0.013764255674775992, zeta = 1395.841060110783, phi_af = 0.0)
# idiosyncratic preferences over debt types (Appendix F.5)
const PREF_VALS = (pc = 26.80964471464508, P_x = 0.010100177700323001, zeta = 979.1028877662793, phi_c_hh = 0.849895423376221,
                   theta = 0.35948637060577526, sigma_v = 1.0850560865324135, sigma_tau = 0.007470699961714958, Fcut = 529.8316906283709)

eq_file(name) = joinpath(@__DIR__, "output", "equilibria", name * ".jls")
load_eq(name) = deserialize(eq_file(name))
function save_eq(f, name)
    isfile(eq_file(name)) || serialize(eq_file(name), f())
    return nothing
end

####### Solutions at the baseline wage #######
function baseline_jobs()
    p = parameters()
    jobs = Dict{String, NamedTuple}("base" => NamedTuple(), "AB_base" => AB_VALS, "CF_base" => CF_VALS, "pref_base" => PREF_VALS)
    jobs["reform_fixed_wage"] = (zeta = p.zeta / 2,)
    jobs["targeted_fixed_wage"] = (zeta_s = 0.62 * p.zeta,)
    # each internally calibrated parameter 10% higher, and other values of kappa (Section 4)
    for name in (:pc, :P_x, :zeta, :theta, :sigma_v)
        jobs["plus10_$name"] = NamedTuple{(name,)}((1.1 * p[name],))
    end
    jobs["plus10_phi_c"] = (phi_c_hh = 1 - 1.1 * (1 - p.phi_c_hh),)
    jobs["kappa_0"], jobs["kappa_0.2"] = (kappa = 0.0,), (kappa = 0.2,)
    return jobs
end

####### General equilibrium: name => (values, economy with the same entry cost, wage bracket) #######
function ge_jobs()
    p = parameters()
    cap(m) = m / 100 * p.Fcut                       # USD million to model units: Fcut stands for USD 100 million
    jobs = Dict{String, Tuple}(
        "reform"      => ((zeta = p.zeta / 2,), "base", (0.9, 1.3)),
        "reform10"    => ((zeta = p.zeta / 10,), "base", (0.9, 1.3)),
        "no_friction" => ((perf_cred = 1.0,), "base", (1.0, 1.6)),
        "AB_reform"   => (merge(AB_VALS, (zeta = AB_VALS.zeta / 2,)), "AB_base", (0.9, 1.3)),
        "CF_reform"   => (merge(CF_VALS, (zeta = CF_VALS.zeta / 2,)), "CF_base", (0.9, 1.3)),
        "pref_reform" => (merge(PREF_VALS, (zeta = PREF_VALS.zeta / 2,)), "pref_base", (0.9, 1.3)),
        "universal"   => ((zeta = 0.62 * p.zeta,), "base", (0.9, 1.3)))
    for m in (50, 75, 150)                          # Table 7
        jobs["targeted_$m"] = ((zeta_s = 0.62 * p.zeta, cap = cap(m)), "base", (0.9, 1.3))
    end
    for t in (0.9, 0.8, 0.7, 0.6, 0.5)              # Figure 4
        jobs["theta_$t"] = ((theta = t * p.theta,), "base", (0.8, 1.3))
        jobs["reform_theta_$t"] = ((zeta = p.zeta / 2, theta = t * p.theta), "base", (0.8, 1.3))
    end
    return jobs
end

function solve_baseline(name)
    save_eq(name) do
        solve_eq(baseline_jobs()[name])
    end
end
function solve_ge(name)
    vals, reference, bracket = ge_jobs()[name]
    save_eq(name) do
        ge_eq(vals, load_eq(reference).c_e; bracket = bracket)
    end
end
