
using DifferentialEquations
using Plots

#données -- temps de relaxation (s)
t1 = 0.92
equation(u,p,t) = (1/t1)*(1.0-u)
u0 = -1.0
tspan = (0.0,5.0)


probleme = ODEProblem(equation,u0,tspan)
solution = solve(probleme, Tsit5(), reltol=1e-8, abstol=1e-8)

plot(solution)
plot!(solution.t, t->1.0-(2.0*exp(-t/t1)))
savefig("$HOME/CH1/PRGMs/relaxation_T1-1HRMN_2.pdf")
