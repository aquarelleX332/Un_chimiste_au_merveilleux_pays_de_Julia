# Fetch required packages.
using Catalyst, OrdinaryDiffEq, Plots, Latexify, Catlab

# Création du modèle.
model = @reaction_network begin
    k₁, E + S --> ES
    k₂, ES --> E + S
    k₃, ES --> P + E
end

# Création de l'EDO à résoudre.
u0 = [:S => 50.0, :E => 10.0, :ES => 0.0, :P => 0.0]
tspan = (0., 200.)
ps = [:k₁ => 0.01, :k₂ => 0.1, :k₃ => 0.1]
ode = ODEProblem(model, u0, tspan, ps)

print(latexify(model; form = :ode))
g = Graph(model)
#savegraph(g, "/home/aquarelle/Mes_Documents/PRGM/Julia/A_chemist_in_Julia-s-Wonderland_multi_doc/CH2/Figures/Michaelis-Menten/Graph_Michaelis-Menten.png")

# Simulate ODE and plot results.
sol = solve(ode)
plot(sol; lw = 5)
xlabel!("temps (u.a.)")
ylabel!("Concentration (u.a.)")
#savefig("/home/aquarelle/Mes_Documents/PRGM/Julia/A_chemist_in_Julia-s-Wonderland_multi_doc/CH2/Figures/Michaelis-Menten/Michaelis-Menten.pdf")
