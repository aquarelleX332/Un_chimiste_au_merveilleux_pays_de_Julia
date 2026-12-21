/*Copyright (c) 2017-20: Christopher Rackauckas, Julia Computing.*/
/*Permission is hereby granted, free of charge, to any person obtaining a copy
*of this software and associated documentation files (the "Software"), to deal
*in the Software without restriction, including without limitation the rights
*to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
*copies of the Software, and to permit persons to whom the Software is
*furnished to do so, subject to the following conditions:
*The above copyright notice and this permission notice shall be included in all
*copies or substantial portions of the Software.
*THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
*IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
*FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
*AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
*LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
*OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
*SOFTWARE.
*/

"""
Illustration de l'usage élémentaire de Catalyst.jl
Cas de la cinétique de Michaelis-Menten
"""


using Catalyst, OrdinaryDiffEq, Plots, Latexify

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
savefig("$HOME/Julia/CH2/Figures/Michaelis-Menten/Michaelis-Menten.pdf")
