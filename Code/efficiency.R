effData <- data.frame(P = c(1250,1000,750,500,250,100,75,50,25, 90), 
                      eff = c(0.26,0.31,0.41,0.59,0.99,2.25,2.44,2.58,3.88, 1.847112))

arrange(effData, P)

lines(effData)

accData <- data.frame(P = c(1250,1000,750,500,250,100,75,50,25, 90),
                      acc = c(32.15, 30.79, 30.23, 28.19, 25.23, 27.64, 11.74, 8.58, 2.00, 15.023)
)

essData <- data.frame(P = c(1250,1000,750,500,250,100,75,50,25),
                      ess = c(589.76, 584.72, 570.88, 539.87, 434.39, 291.08, 209.824, 129.80, 43.45))

plot(essData, type = "b")


accData <- arrange(accData, P)

plot(accData, type = "b", pch = 4)
points(accData[accData$P==100,], col = "red", pch = 4)
