setwd("C:/Users/Bernardo Aroca/OneDrive/Escritorio/tesis/Funciones_pdf_2")
setwd("C:/Users/Bernardo Aroca/OneDrive/Escritorio/tesis")

##########
#Exponencial
###########
p1 <- 0.2
p2 <- 0.5
p3 <- 1.0
p4 <- 1.5

t <- seq(0, 5, length.out = 300)

aa <- expression(lambda==0.2, lambda==0.5, lambda==1.0, lambda==1.5)

# --- G1: Densidad f(t) ---
pdf("exp_f_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, dexp(t, p1), type="l", col="blue", lwd=2, ylim=c(0, 1.6), 
     ylab="f(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, dexp(t, p2), col="red", lwd=2)
lines(t, dexp(t, p3), col="darkgreen", lwd=2)
lines(t, dexp(t, p4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G2: Sobrevivencia S(t) ---
pdf("exp_S_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, pexp(t, p1, lower.tail=F), type="l", col="blue", lwd=2, 
     ylim=c(0, 1), ylab="S(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, pexp(t, p2, lower.tail=F), col="red", lwd=2)
lines(t, pexp(t, p3, lower.tail=F), col="darkgreen", lwd=2)
lines(t, pexp(t, p4, lower.tail=F), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G3: Riesgo lambda(t) ---
pdf("exp_h_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, rep(p1, length(t)), type="l", col="blue", lwd=2, 
     ylim=c(0, 2), ylab=expression(lambda(t)), xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, rep(p2, length(t)), col="red", lwd=2)
lines(t, rep(p3, length(t)), col="darkgreen", lwd=2)
lines(t, rep(p4, length(t)), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()


##########
#Weibull
###########

rho1 <- 0.5; l1 <- 1.0
rho2 <- 1.0; l2 <- 1.0
rho3 <- 1.5; l3 <- 1.0
rho4 <- 3.0; l4 <- 2.0

t <- seq(0.01, 5, length.out = 300)

f_weib <- function(t, rho, lam) {
  lam * rho * (t^(rho - 1)) * exp(-lam * (t^rho))
}

S_weib <- function(t, rho, lam) {
  exp(-lam * (t^rho))
}

lambda_weib <- function(t, rho, lam) {
  lam * rho * (t^(rho - 1))
}

aa <- expression(paste(rho==0.5, ", ", lambda==1.0), 
                 paste(rho==1.0, ", ", lambda==1.0),
                 paste(rho==1.5, ", ", lambda==1.0), 
                 paste(rho==3.0, ", ", lambda==2.0))

# --- G1: Densidad f(t) ---
pdf("weibull_f_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, f_weib(t, rho1, l1), type="l", col="blue", lwd=2, ylim=c(0, 1.5), 
     ylab="f(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, f_weib(t, rho2, l2), col="red", lwd=2)
lines(t, f_weib(t, rho3, l3), col="darkgreen", lwd=2)
lines(t, f_weib(t, rho4, l4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G2: Sobrevivencia S(t) ---
pdf("weibull_S_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, S_weib(t, rho1, l1), type="l", col="blue", lwd=2, ylim=c(0, 1), 
     ylab="S(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, S_weib(t, rho2, l2), col="red", lwd=2)
lines(t, S_weib(t, rho3, l3), col="darkgreen", lwd=2)
lines(t, S_weib(t, rho4, l4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G3: Riesgo lambda(t) ---
pdf("weibull_h_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, lambda_weib(t, rho1, l1), type="l", col="blue", lwd=2, ylim=c(0, 4), 
     ylab=expression(lambda(t)), xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, lambda_weib(t, rho2, l2), col="red", lwd=2)
lines(t, lambda_weib(t, rho3, l3), col="darkgreen", lwd=2)
lines(t, lambda_weib(t, rho4, l4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()


##########
#Gompertz
###########

library(flexsurv)

e1 <- 0.2; r1 <- 0.1
e2 <- 0.4; r2 <- 0.1
e3 <- 0.7; r3 <- 0.1
e4 <- 1.0; r4 <- 0.3

t <- seq(0, 8, length.out = 300)

aa <- expression(paste(varphi==0.2, ", ", lambda==0.1), 
                 paste(varphi==0.4, ", ", lambda==0.1),
                 paste(varphi==0.7, ", ", lambda==0.1), 
                 paste(varphi==1.0, ", ", lambda==0.3))

# --- G1: Densidad f(t) ---
pdf("gompertz_f_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, dgompertz(t, e1, r1), type="l", col="blue", lwd=2, ylim=c(0, 0.6), 
     ylab="f(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, dgompertz(t, e2, r2), col="red", lwd=2)
lines(t, dgompertz(t, e3, r3), col="darkgreen", lwd=2)
lines(t, dgompertz(t, e4, r4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G2: Sobrevivencia S(t) ---
pdf("gompertz_S_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, pgompertz(t, e1, r1, lower.tail=F), type="l", col="blue", lwd=2, ylim=c(0, 1), 
     ylab="S(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, pgompertz(t, e2, r2, lower.tail=F), col="red", lwd=2)
lines(t, pgompertz(t, e3, r3, lower.tail=F), col="darkgreen", lwd=2)
lines(t, pgompertz(t, e4, r4, lower.tail=F), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G3: Riesgo lambda(t) ---
pdf("gompertz_h_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, hgompertz(t, e1, r1), type="l", col="blue", lwd=2, ylim=c(0, 8), 
     ylab=expression(lambda(t)), xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, hgompertz(t, e2, r2), col="red", lwd=2)
lines(t, hgompertz(t, e3, r3), col="darkgreen", lwd=2)
lines(t, hgompertz(t, e4, r4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()


##########
#Gamma
###########

s1 <- 0.5; r1 <- 1.0
s2 <- 1.5; r2 <- 1.0
s3 <- 3.0; r3 <- 1.0
s4 <- 5.0; r4 <- 2.0

t <- seq(0, 8, length.out = 300)

aa <- expression(paste(beta==0.5, ", ", lambda==1.0), 
                 paste(beta==1.5, ", ", lambda==1.0),
                 paste(beta==3.0, ", ", lambda==1.0), 
                 paste(beta==5.0, ", ", lambda==2.0))

# --- G1: Densidad f(t) ---
pdf("gamma_f_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, dgamma(t, s1, r1), type="l", col="blue", lwd=2, ylim=c(0, 1), 
     ylab="f(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, dgamma(t, s2, r2), col="red", lwd=2)
lines(t, dgamma(t, s3, r3), col="darkgreen", lwd=2)
lines(t, dgamma(t, s4, r4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G2: Sobrevivencia S(t) ---
pdf("gamma_S_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, pgamma(t, s1, r1, lower.tail=F), type="l", col="blue", lwd=2, ylim=c(0, 1), 
     ylab="S(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, pgamma(t, s2, r2, lower.tail=F), col="red", lwd=2)
lines(t, pgamma(t, s3, r3, lower.tail=F), col="darkgreen", lwd=2)
lines(t, pgamma(t, s4, r4, lower.tail=F), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G3: Riesgo lambda(t) ---
pdf("gamma_h_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, dgamma(t, s1, r1)/pgamma(t, s1, r1, lower.tail=F), type="l", col="blue", lwd=2, ylim=c(0, 2.5), 
     ylab=expression(lambda(t)), xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, dgamma(t, s2, r2)/pgamma(t, s2, r2, lower.tail=F), col="red", lwd=2)
lines(t, dgamma(t, s3, r3)/pgamma(t, s3, r3, lower.tail=F), col="darkgreen", lwd=2)
lines(t, dgamma(t, s4, r4)/pgamma(t, s4, r4, lower.tail=F), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()


##########
#Wald (Gaussiana Inversa)
###########

library(statmod)

m1 <- 1.0; s1 <- 0.2
m2 <- 1.0; s2 <- 1.0
m3 <- 1.5; s3 <- 2.0
m4 <- 2.0; s4 <- 0.5

t <- seq(0.01, 5, length.out = 300)

aa <- expression(paste(mu==1.0, ", ", lambda==0.2), 
                 paste(mu==1.0, ", ", lambda==1.0),
                 paste(mu==1.5, ", ", lambda==2.0), 
                 paste(mu==2.0, ", ", lambda==0.5))

# --- G1: Densidad f(t) ---
pdf("wald_f_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, dinvgauss(t, m1, s1), type="l", col="blue", lwd=2, ylim=c(0, 1.5), 
     ylab="f(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, dinvgauss(t, m2, s2), col="red", lwd=2)
lines(t, dinvgauss(t, m3, s3), col="darkgreen", lwd=2)
lines(t, dinvgauss(t, m4, s4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G2: Sobrevivencia S(t) ---
pdf("wald_S_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, pinvgauss(t, m1, s1, lower.tail=F), type="l", col="blue", lwd=2, ylim=c(0, 1), 
     ylab="S(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, pinvgauss(t, m2, s2, lower.tail=F), col="red", lwd=2)
lines(t, pinvgauss(t, m3, s3, lower.tail=F), col="darkgreen", lwd=2)
lines(t, pinvgauss(t, m4, s4, lower.tail=F), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G3: Riesgo lambda(t) ---
pdf("wald_h_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, dinvgauss(t, m1, s1)/pinvgauss(t, m1, s1, lower.tail=F), type="l", col="blue", lwd=2, ylim=c(0, 2), 
     ylab=expression(lambda(t)), xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, dinvgauss(t, m2, s2)/pinvgauss(t, m2, s2, lower.tail=F), col="red", lwd=2)
lines(t, dinvgauss(t, m3, s3)/pinvgauss(t, m3, s3, lower.tail=F), col="darkgreen", lwd=2)
lines(t, dinvgauss(t, m4, s4)/pinvgauss(t, m4, s4, lower.tail=F), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()


##########
#Birnbaum-Saunders
###########

f_bs <- function(t, a, b) {
  z <- (sqrt(t/b) - sqrt(b/t)) / a
  ((sqrt(t/b) + sqrt(b/t)) / (2 * a * t)) * dnorm(z)
}

s_bs <- function(t, a, b) {
  z <- (sqrt(t/b) - sqrt(b/t)) / a
  1 - pnorm(z)
}

a1 <- 0.5; b1 <- 1.0
a2 <- 1.0; b2 <- 1.0
a3 <- 1.5; b3 <- 1.0
a4 <- 0.5; b4 <- 2.0

t <- seq(0.01, 6, length.out = 300)

aa <- expression(paste(alpha==0.5, ", ", beta==1.0), 
                 paste(alpha==1.0, ", ", beta==1.0),
                 paste(alpha==1.5, ", ", beta==1.0), 
                 paste(alpha==0.5, ", ", beta==2.0))

# --- G1: Densidad f(t) ---
pdf("bs_f_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, f_bs(t, a1, b1), type="l", col="blue", lwd=2, ylim=c(0, 1.2), 
     ylab="f(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, f_bs(t, a2, b2), col="red", lwd=2)
lines(t, f_bs(t, a3, b3), col="darkgreen", lwd=2)
lines(t, f_bs(t, a4, b4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G2: Sobrevivencia S(t) ---
pdf("bs_S_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, s_bs(t, a1, b1), type="l", col="blue", lwd=2, ylim=c(0, 1), 
     ylab="S(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, s_bs(t, a2, b2), col="red", lwd=2)
lines(t, s_bs(t, a3, b3), col="darkgreen", lwd=2)
lines(t, s_bs(t, a4, b4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()

# --- G3: Riesgo lambda(t) ---
pdf("bs_h_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, f_bs(t, a1, b1)/s_bs(t, a1, b1), type="l", col="blue", lwd=2, ylim=c(0, 1.5), 
     ylab=expression(lambda(t)), xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, f_bs(t, a2, b2)/s_bs(t, a2, b2), col="red", lwd=2)
lines(t, f_bs(t, a3, b3)/s_bs(t, a3, b3), col="darkgreen", lwd=2)
lines(t, f_bs(t, a4, b4)/s_bs(t, a4, b4), col="orange", lwd=2)
legend("topright", legend=aa, col=c("blue","red","darkgreen","orange"), 
       lwd=2, bty="n", cex=2.0)
grid()
dev.off()


#################
#Lindley Ponderada
#####################
# 1. Función de Densidad f(t)
f_wl <- function(t, lam, phi) {
  (lam^(phi + 1) * t^(phi - 1) * (1 + t) * exp(-lam * t)) / ((lam + phi) * gamma(phi))
}

# 2. Función de Sobrevivencia S(t) optimizada numéricamente
s_wl <- function(t, lam, phi) {
  term1 <- pgamma(lam * t, shape = phi, lower.tail = FALSE)
  term2 <- ((lam * t)^phi * exp(-lam * t)) / ((lam + phi) * gamma(phi))
  return(term1 + term2)
}

# Parámetros (Ajustados para mostrar riesgos en forma de bañera y monótono crecientes)
l1 <- 0.5; p1 <- 0.2  # phi < 1 (Bañera)
l2 <- 1.0; p2 <- 0.5  # phi < 1 (Bañera)
l3 <- 0.5; p3 <- 0.8  # phi < 1 (Bañera)
l4 <- 1.5; p4 <- 1.5  # phi > 1 (Monótono creciente) -> Coherente con tu texto

t <- seq(0.01, 6, length.out = 300)

aa <- expression(paste(lambda==0.5, ", ", phi==0.2), 
                 paste(lambda==1.0, ", ", phi==0.5),
                 paste(lambda==0.5, ", ", phi==0.8), 
                 paste(lambda==1.5, ", ", phi==1.5))

colores <- c("blue", "red", "darkgreen", "orange")

# --- G1: Densidad f(t) ---
pdf("wl_f_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, f_wl(t, l1, p1), type="l", col=colores[1], lwd=2, ylim=c(0, 0.8), 
     ylab="f(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, f_wl(t, l2, p2), col=colores[2], lwd=2)
lines(t, f_wl(t, l3, p3), col=colores[3], lwd=2)
lines(t, f_wl(t, l4, p4), col=colores[4], lwd=2)
legend("topright", legend=aa, col=colores, lwd=2, bty="n", 
       cex=1.3, seg.len=2, inset=0.02)
grid()
dev.off()

# --- G2: Sobrevivencia S(t) ---
pdf("wl_S_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, s_wl(t, l1, p1), type="l", col=colores[1], lwd=2, ylim=c(0, 1), 
     ylab="S(t)", xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, s_wl(t, l2, p2), col=colores[2], lwd=2)
lines(t, s_wl(t, l3, p3), col=colores[3], lwd=2)
lines(t, s_wl(t, l4, p4), col=colores[4], lwd=2)
legend("topright", legend=aa, col=colores, lwd=2, bty="n", 
       cex=1.3, seg.len=2, inset=0.02)
grid()
dev.off()

# --- G3: Riesgo h(t) ---
pdf("wl_h_t.pdf", width = 8, height = 7)
par(mai=c(0.9, 0.99, 0.05, 0.05)) 
plot(t, f_wl(t, l1, p1)/s_wl(t, l1, p1), type="l", col=colores[1], lwd=2, ylim=c(0, 2), 
     ylab=expression(h(t)), xlab="Tiempo", cex.lab=1.8, cex.axis=1.4, las=1)
lines(t, f_wl(t, l2, p2)/s_wl(t, l2, p2), col=colores[2], lwd=2)
lines(t, f_wl(t, l3, p3)/s_wl(t, l3, p3), col=colores[3], lwd=2)
lines(t, f_wl(t, l4, p4)/s_wl(t, l4, p4), col=colores[4], lwd=2)
legend("topright", legend=aa, col=colores, lwd=2, bty="n", 
       cex=1.3, seg.len=2, inset=0.02)
grid()
dev.off()
