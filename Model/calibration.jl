########################## CALIBRATION ##########################
# Finds the internally calibrated parameters (Table 1) and those of the alternative models (Table 5 and Appendix F.5) by minimizing the
# sum of the absolute percentage deviations of the targeted moments from the data with Nelder-Mead. The results are stored in
# parameters() (model.jl) and in equilibria.jl, so run_all.jl does not need this script.
#     julia --project=. calibration.jl            about four hours

cd(@__DIR__)
include("model.jl")
include("functions/equilibrium.jl")
using CSV, DataFrames, Optim

data = CSV.read("../Data/output/calib_targets.csv", DataFrame)
data_moment(m, g) = data[findfirst(==(m), data.moment), g]
const SHARE_SMALL = data_moment("Share of small firms", :all)

# target => (value in the data, value in the model)
const TARGETS = Dict(
    :d2c     => (data_moment("Debt to collateral", :all), m -> m.all.d2c),
    :rate    => (data_moment("Interest rate", :all), m -> m.all.rate),
    :liqprob => (data_moment("Liquidation prob.", :all), m -> m.all.liqprob),
    :CFrel   => (data_moment("CF reliance", :all), m -> m.all.CFrel),
    :CFshare => (data_moment("CF-based to total debt", :all), m -> m.all.CFshare),
    :liq_gap => (data_moment("Liquidation prob.", :small) - data_moment("Liquidation prob.", :large), m -> m.small.liqprob - m.large.liqprob),
    :CFrel_small => (data_moment("CF reliance", :small), m -> m.small.CFrel),
    :CFrel_large => (data_moment("CF reliance", :large), m -> m.large.CFrel))

# the debt cutoff that brings the share of small borrowers closest to the data
function fit_Fcut(SumPol, mu)
    b = SumPol[1:end-1, 4]
    levels = sort(unique(b[b .> 0]))
    cuts = [levels[2:end]; 2 * levels[end]]
    share(F) = sum(mu[0 .< b .< F]) / sum(mu[b .> 0])
    return cuts[argmin([abs(share(F) - SHARE_SMALL) for F in cuts])]
end

# model moments at the parameter values vals, with the entry cost set so that the wage is one
function model_moments(vals)
    return with_params(vals) do
        SumPol, e_chain, Fmat = FirmOptim(1.0)
        mu, _ = stat_dist(SumPol, Fmat, EntryValue(SumPol, e_chain)[2])
        Fcut = fit_Fcut(SumPol, mu)
        (moments(SumPol, mu; Fcut = Fcut), Fcut)
    end
end

const UPPER = (pc = Inf, P_x = 1.0, zeta = Inf, phi_c_hh = 1.0, theta = 1.0, sigma_v = 5.0, sigma_tau = Inf)

# calibrate: start = initial values of the calibrated parameters, fixed = other values that differ from parameters().
# All parameters are positive and below UPPER; owner and lender together cannot get more than the value of the reorganized firm.
function calibrate(start, targets; fixed = NamedTuple())
    names = keys(start)
    function loss(x)
        vals = NamedTuple{names}(Tuple(x))
        all(0 < vals[n] < UPPER[n] for n in names) || return 1e10
        with_params(() -> 1 - parameters().phi_c_hh + parameters().theta <= 1, merge(fixed, vals)) || return 1e10
        m, _ = model_moments(merge(fixed, vals))
        return sum(abs(TARGETS[t][2](m) - TARGETS[t][1]) / abs(TARGETS[t][1]) for t in targets)
    end
    result = optimize(loss, collect(start), NelderMead(), Optim.Options(iterations = 200, f_reltol = 0.002))
    vals = NamedTuple{names}(Tuple(Optim.minimizer(result)))
    m, Fcut = model_moments(merge(fixed, vals))
    println("loss ", Optim.minimum(result), "\n", merge(vals, (Fcut = Fcut,)))
    foreach(t -> println("  ", rpad(t, 12), " data ", TARGETS[t][1], "  model ", TARGETS[t][2](m)), targets)
    return vals
end

####### Baseline: six parameters, six targets (Table 2) #######
start = (pc = 29.554562310034584, P_x = 0.011489532521974516, zeta = 1245.6986333483994, phi_c_hh = 0.9631949270548317,
         theta = 0.23505281782024878, sigma_v = 1.129904953706714)
println("\nBaseline")
calibrate(start, (:d2c, :rate, :liqprob, :CFrel, :CFshare, :liq_gap))

####### Only asset-based and only CF-based debt: three parameters, three targets (Table 5) #######
p = parameters()
start = (pc = p.pc, P_x = p.P_x, zeta = p.zeta)
println("\nOnly asset-based debt")
calibrate(start, (:d2c, :rate, :liqprob); fixed = (theta = 0.0,))
println("\nOnly CF-based debt")
calibrate(start, (:d2c, :rate, :liqprob); fixed = (phi_af = 0.0,))

####### Idiosyncratic preferences over debt types: seven parameters, seven targets (Appendix F.5) #######
start = (pc = 26.80964471464508, P_x = 0.010100177700323001, zeta = 979.1028877662793, phi_c_hh = 0.849895423376221, theta = 0.35948637060577526,
         sigma_v = 1.0850560865324135, sigma_tau = 0.007470699961714958)
println("\nIdiosyncratic preferences over debt types")
calibrate(start, (:d2c, :rate, :liqprob, :CFshare, :liq_gap, :CFrel_small, :CFrel_large))
