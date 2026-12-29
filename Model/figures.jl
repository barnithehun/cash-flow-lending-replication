########################## FIGURES ##########################
# Figures 2, 3, 4, F.1 and F.2, saved as PDF in output/. Uses the objects of tables.jl

using Plots, Measures

default(framestyle = :box, grid = false, foreground_color_legend = nothing, background_color_legend = nothing)
save_figure(fig, name) = savefig(fig, joinpath("output", name * ".pdf"))


####### Figure 2: liquidation probability by total liabilities #######
# borrowers by their debt, in the brackets of the IDB from USD 1 million upwards
idb = CSV.read("../Data/output/liquidation_by_size.csv", DataFrame)
upper = [1e7, 5e7, 1e8, 5e8, 1e9, Inf]
lower = [1e6; upper[1:end-1]]
bracket_labels = ["1m–10m", "10m–50m", "50m–100m", "100m–500m", "500m–1bn", "above 1bn"]
function liq_by_size(E)
    usd = 1e6 .* usd_m.(E.SumPol[1:end-1, 4])
    return [100 * wmean(E.SumPol[1:end-1, 14], cont_mass(E), (usd .> lo) .& (usd .<= hi)) for (lo, hi) in zip(lower, upper)]
end
figure_2 = plot(xlabel = "Total liabilities, USD", ylabel = "Liquidation probability, %", ylims = (0, 100), legend = :topright, size = (760, 420),
                margin = 5mm, tickfontsize = 10, guidefontsize = 11, legendfontsize = 10, xticks = (1:6, bracket_labels))
plot!(figure_2, 1:6, [idb.liquidated[findfirst(==(hi), idb.upper)] for hi in upper], label = "data (IDB)", lw = 2, color = :black, linestyle = :dash,
      marker = :diamond, markersize = 6)
plot!(figure_2, 1:6, liq_by_size(Base_), label = "model, baseline (ζ)", lw = 3, color = :navy, marker = :circle, markersize = 6)
plot!(figure_2, 1:6, liq_by_size(Reform), label = "model, reform (ζ/2)", lw = 3, color = :firebrick, marker = :square, markersize = 5)
save_figure(figure_2, "Figure_2")


####### Figure 3: firms across productivity states #######
mass_e = Dict(name => by_e(E.mu) for (name, E) in ("base" => Base_, "reform" => Reform, "reform10" => Reform10, "none" => NoFriction))
shown = findall(max.(mass_e["base"] ./ sum(mass_e["base"]), mass_e["none"] ./ sum(mass_e["none"])) .> 1e-3)     # states with firms
panels = map([("Firm mass", v -> v), ("Share of firms", v -> v ./ sum(v))]) do (label, f)
    fig = plot(xlabel = "Productivity", ylabel = label, legend = :topright, tickfontsize = 10, guidefontsize = 12, legendfontsize = 10)
    plot!(fig, e_vals[shown], f(mass_e["none"])[shown], label = "perfect credit", lw = 2, color = :black)
    plot!(fig, e_vals[shown], f(mass_e["base"])[shown], label = "baseline (ζ)", lw = 3, color = :navy)
    plot!(fig, e_vals[shown], f(mass_e["reform"])[shown], label = "reform (ζ/2)", lw = 3, color = :firebrick, linestyle = :dash)
    plot!(fig, e_vals[shown], f(mass_e["reform10"])[shown], label = "reform (ζ/10)", lw = 2.5, color = :seagreen, linestyle = :dashdot)
end
save_figure(plot(panels..., layout = (1, 2), size = (1200, 460), margin = 8mm), "Figure_3")


####### Figure 4: cheaper reorganization combined with a lower lender share #######
figure_4 = plot(size = (720, 290), xflip = true, xticks = (theta_cuts, string.(theta_cuts)), xlims = (0.47, 1.03), xlabel = "θ, multiple of baseline",
                ylabel = "% relative to baseline", ylims = (-1.95, 2.0), yticks = -1.5:0.5:1.5, tickfontsize = 11, guidefontsize = 12,
                legendfontsize = 11, legend = :bottomleft, left_margin = 4mm, bottom_margin = 5mm)
hline!(figure_4, [0], color = :black, lw = 0.8, label = "")
vline!(figure_4, [theta_zero], color = :gray55, lw = 1, ls = :dot, label = "")
plot!(figure_4, theta_cuts, theta_sweep.reform_YL, lw = 2.5, color = :navy, marker = :circle, ms = 4, msw = 0, label = "ζ/2 and lower θ: Y/L")
plot!(figure_4, theta_cuts, theta_sweep.reform_C, lw = 2.5, color = :seagreen, ls = :dash, marker = :diamond, ms = 4, msw = 0, label = "ζ/2 and lower θ: C")
plot!(figure_4, theta_cuts, theta_sweep.alone_YL, lw = 2.5, color = :firebrick, ls = :dashdot, marker = :square, ms = 3.5, msw = 0, label = "lower θ alone: Y/L")
annotate!(figure_4, theta_zero - 0.01, 1.75, text("Y/L gain lost: θ ≈ $(round(theta_zero, digits = 2))", 9, :gray35, :left))
save_figure(figure_4, "Figure_4")


####### Figure F.1: firms around a default #######
# Producing firms, year 0 is the default. Before: firms weighted by the probability that they are reorganized (liquidated) j years
# later. After: the reorganized firms from their fresh start.
function event_study(E; years = 5)
    ev = events(E)
    n = length(E.mu)
    T, Treo = transitions(ev, n)
    cont, c, S = continuing(E), cont_mass(E), E.SumPol[1:end-1, :]
    k, b, q, e = S[:, 3], S[:, 4], S[:, 9], S[:, 2]
    kpos = k .> 0
    profit, interest = by_state(ev, ev.profit, n), (1 .- q) .* b
    d2k = b ./ max.(k, eps())
    k_avg, e_avg = wmean(k, c, kpos), wmean(e, c, kpos)
    coverage(w) = sum((w .* profit)[b .> 0]) / sum((w .* interest)[b .> 0])
    stats(w) = [wmean(k, w) / k_avg, wmean(e, w) / e_avg, wmean(d2k, w, (b .> 0) .& kpos .& (q .>= 0.5) .& (d2k .<= 3)), coverage(w)]

    function before(event)
        h, out = by_state(ev, event, n) .* kpos, Vector{Float64}[]
        for j in 1:years
            pushfirst!(out, stats(c .* h))
            h = T' * (cont .* h)                    # probability that the event happens one year later
        end
        return out
    end
    after, d = Vector{Float64}[], Treo * (c .* kpos)
    for t in 0:years
        push!(after, stats(d .* cont))
        d = T * (d .* cont)
    end
    return (reorganized = reduce(hcat, [before(ev.pdef .* (1 .- ev.liq)); after]), liquidated = reduce(hcat, before(ev.pdef .* ev.liq)),
            coverage = coverage(c .* kpos))
end
ES, ESR = event_study(Base_), event_study(Reform)
panels = map(enumerate(["capital (rel.)", "productivity (rel.)", "debt/capital", "interest coverage"])) do (j, title)
    fig = plot(title = title, xlabel = "years from the default", legend = j == 4 ? :bottomright : :best, titlefontsize = 10, guidefontsize = 9, tickfontsize = 8,
               legendfontsize = 8, left_margin = 3mm)
    plot!(fig, -5:5, ES.reorganized[j, :], marker = :circle, markersize = 3, lw = 2, color = :navy, markerstrokecolor = :navy, label = "reorganized, baseline")
    plot!(fig, -5:5, ESR.reorganized[j, :], marker = :square, markersize = 3, lw = 2, linestyle = :dash, color = :firebrick, markerstrokecolor = :firebrick,
          label = "reorganized, ζ/2")
    plot!(fig, -5:-1, ES.liquidated[j, :], marker = :diamond, markersize = 3, lw = 2, linestyle = :dot, color = :seagreen, markerstrokecolor = :seagreen,
          label = "liquidated, baseline")
    j == 4 && hline!(fig, [ES.coverage], color = :black, linestyle = :dot, label = "average producing firm")
    vline!(fig, [-0.5], color = :gray, label = "")
end
save_figure(plot(panels..., layout = (2, 2), size = (900, 600), bottom_margin = 4mm), "Figure_F1")


####### Figure F.2: interest rate and CF reliance against the probability of liquidation #######
# k', b', the probability of default and the lender's payoffs are held at their equilibrium values
state(x_i, e_i) = x_i + (e_i - 1) * x_size
firms_F2 = [(state(20, 17), "A. Entrant without cash on hand"), (state(23, 19), "B. Firm with little cash on hand")]
gam_vec = 0:0.005:1
style = (legend = false, tickfontsize = 10, guidefontsize = 11, titlefontsize = 12)
top, bottom = [], []
for (j, (st, title)) in enumerate(firms_F2)
    pdef, gam0, Pi_liq, Pi_reo, b = S[st, 8], S[st, 14], S[st, 15], S[st, 16], S[st, 4]
    i = findall(==(st), ev.s)
    w = ev.prob[i] .* ev.pdef[i] .* (1 .- ev.liq[i])
    curve = [fn_Tau_Q(pdef, g, Pi_liq, Pi_reo, b, p.beta, p.kappa, pdef * (1 - g) .* w ./ sum(w), p.theta .* ev.V_reo[i]) for g in gam_vec]
    r, tau = [100 * (1 / q - 1) for (q, _) in curve], last.(curve)
    g_AB = gam_vec[findfirst(==(0.0), tau)]                 # the firm borrows only against assets from here on
    in_text("F.4", "$title: probability of default, %", 100 * pdef)
    in_text("F.4", "$title: interest rate if liquidation is impossible, %", r[1])
    in_text("F.4", "$title: interest rate if liquidation is certain, %", r[end])

    lo, hi = extrema(r)
    pad = 0.08 * (hi - lo)
    fig = plot(; title = title, ylabel = j == 1 ? "Interest rate (%)" : "", ylims = (lo - pad, hi + 2pad), style...)
    vspan!(fig, [g_AB, 1.0], color = :gray90, lw = 0)
    plot!(fig, gam_vec, r, lw = 3, color = :navy)
    scatter!(fig, [gam0], [100 * (1 / S[st, 9] - 1)], color = :firebrick, ms = 6, msw = 0)
    annotate!(fig, 0.99, hi + pad, text("asset-based debt", 10, :gray40, :right))
    push!(top, fig)
    fig = plot(; xlabel = "Liquidation probability in default, γ", ylabel = j == 1 ? "CF reliance, τ" : "", ylims = (-0.06, 1.08), yticks = 0:0.25:1, style...)
    vspan!(fig, [g_AB, 1.0], color = :gray90, lw = 0)
    plot!(fig, gam_vec, tau, lw = 3, color = :navy, linetype = :steppost)
    scatter!(fig, [gam0], [S[st, 17]], color = :firebrick, ms = 6, msw = 0)
    push!(bottom, fig)
end
save_figure(plot(top..., bottom..., layout = (2, 2), size = (900, 560), left_margin = 4mm, bottom_margin = 4mm, top_margin = 2mm), "Figure_F2")

save_table("numbers_in_text", numbers)
