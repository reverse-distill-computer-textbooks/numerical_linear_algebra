# Appendix · The Definition of Numerical Analysis

## Why and when

A useful lens is to ask how continuous quantities or ideal algebraic solutions can be approximated by finite computation. Separate discretization error, iteration error, and floating-point error: changing precision cannot make a coarse model more faithful.

## What can go wrong

A computed answer should carry an accuracy claim tied to the problem, not just digits. Use reference cases, test how refinement changes error, and keep conditioning separate from whether an algorithm makes reasonable use of the available precision.

## Worked check

**Question.** A mesh refinement halves an error from 0.04 to 0.02, and increasing floating-point precision barely changes either result. What is the likely next step?

**Answer.** Investigate the discretization and its convergence rate before allocating more precision. The numbers are consistent with first-order discretization error dominating, but two points alone do not establish the asymptotic rate.
