# 🔹 Numerical Analysis: Function Approximation & Prediction 📊

**Author:** Miltiadis Lefkopoulos  


This repository contains solutions to numerical analysis exercises, implementing function approximation, numerical integration, and cryptocurrency price prediction. All methods are implemented **from scratch in C++** without using built-in high-level functions.

---

## 📝 About

This project demonstrates classical numerical methods applied to:

- 🎯 **Sine function approximation** using polynomials, splines, and least squares.  
- 📈 **Numerical integration** of the sine function using Simpson’s and trapezoidal rules.  
- 💹 **Estimation of cryptocurrency closing prices** using polynomial least squares.  

The focus is on understanding the underlying algorithms and analyzing approximation accuracy.

---

## 🛠 Exercises

### Exercise 5: Sine Function Approximation 🌊
- **Goal:** Approximate the sine function for any angle.  
- **Methods:**  
  - **Polynomial Interpolation 🧮:** Divided differences with 10 points. Accuracy: 7–20 decimals at interpolation points; ~3 decimals over dense points.  
  - **Cubic Splines 🪢:** 9 intervals, ensuring continuity of first and second derivatives. Accuracy varies; sometimes drops for dense points.  
  - **Least Squares 📐:** 3rd-degree polynomial fit. Accuracy ranges 1–3 decimals; drops for dense points.  
- **Analysis:** Compared all methods using 200 points over \([-π, π]\) and plotted approximation errors.

---

### Exercise 6: Numerical Integration of Sine ∫
- **Goal:** Compute the integral of sine over \([0, π/2]\).  
- **Methods:**  
  - **Simpson’s Rule 🟦:** Achieved ~6 decimal digits of accuracy.  
  - **Trapezoidal Rule 🟥:** Achieved ~2 decimal digits of accuracy.  
- **Analysis:** Compared theoretical and arithmetic errors.

---

### Exercise 7: Cryptocurrency Price Prediction 💰
- **Goal:** Estimate closing prices of cryptocurrencies using previous 10 days of data.  
- **Cryptocurrencies:** BTC and ETH  
- **Method:** Polynomial least squares (2nd, 3rd, 4th degree).  
- **Results:**  
  - ✅ Next-day predictions are satisfactory.  
  - ❌ 5-day-ahead predictions are less accurate due to market volatility.  

---