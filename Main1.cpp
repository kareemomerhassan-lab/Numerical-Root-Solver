/*Add the functions for the methods, and a function that displays all the thingies*/

#include <stdio.h>
#include <math.h>

double f(double* coeff, int degree, double x) {
	double result = coeff[0];
	for (int i = 1; i <= degree; i++) {
		result = result * x + coeff[i];
	}
	return result;
}
double deriv(double* coeff, int degree, double x) {/*finding derivative using central method and lowest h for high acc*/
	double h = 0.0000011;
	return (f(coeff, degree, x + h) - f(coeff, degree, x - h)) / (2 * h);
}
double numberin(const char text[]) {
	double val;
	printf("%s", text);
	while (scanf_s("%lf", &val) != 1) {
		scanf_s("%*s");                     /* throw away the bad input */
		printf("Please enter a valid REAL number ");
	}
	return val;

}
void disp(const char method[], double* coeff, int degree, double root, int iterations, const char reason[]) {
	printf("all right after some computing we have the result\n");
	printf("for the %s method\n", method);
	printf("The approximate root is %.10f\n", root);
	printf("f(%.10f)= %e\n", root, f(coeff, degree, root));   /* was %d, which is for ints */
	printf("the iterations where %d\n", iterations);
	printf("It stopped computing because %s\n", reason);
	printf("Just remeber that this isnt an actual solution but an approximation, you can always repeat it with more iterations\n");


}
void Bisection(double* coeff, int degree, double a, double b, double tolerance, int max) {
	double fa = f(coeff, degree, a), fb = f(coeff, degree, b), p, fp;/*these are f(a) f(b) p and f(p) respectively*/
	if (!isfinite(fa) || !isfinite(fb)) {
		printf("undtermined values for f(a) and f(b) or infinite\n");
		return;
	}
	if (fa == 0) {
		disp("Bisection", coeff, degree, a, 0, "f(a) is EXACTLY 0");
		return;
	}
	if (fb == 0) {
		disp("Bisection", coeff, degree, b, 0, "f(b) is EXACTLY 0");
		return;
	}
	if ((fa > 0 && fb > 0) || (fa < 0 && fb < 0)) {
		printf("the conditions for bisection has been violated as f(a)*f(b)>0\n");
		return;
	}
	for (int i = 1; i <= max; i++) {
		p = (a + b) / 2;
		fp = f(coeff, degree, p);
		if (!isfinite(fp)) {
			printf("the method has stopped because f(p) is an invalid value and therefore there is no root\n");
			return;
		}
		if (fp == 0) {
			disp("Bisection", coeff, degree, p, i, "f(p) is 0");
			return;
		}
		if ((fa > 0 && fp > 0) || (fa < 0 && fp < 0)) { a = p; fa = fp; } //this is the logic that determines if p becomes a or b in the next step
		else { b = p; }
		if ((b - a) / 2 < tolerance) {
			disp("Bisection", coeff, degree, (a + b) / 2, i, "tolerance was met");
			return;
		}
	}
	disp("Bisection", coeff, degree, (a + b) / 2, max, "iteration limit reached, because tolerance wasnt met");
}
void false_position(double* coeff, int degree, double a, double b, double tolerance, int max) {
	double fa = f(coeff, degree, a), fb = f(coeff, degree, b), x1 = a, x0 = a, fx1;
	if (!isfinite(fa) || !isfinite(fb)) {
		printf("undtermined values for f(a) and f(b) or infinite\n");
		return;
	}
	if (fa == 0) {
		disp("False Position", coeff, degree, a, 0, "f(a) is EXACTLY 0");
		return;
	}
	if (fb == 0) {
		disp("False Position", coeff, degree, b, 0, "f(b) is EXACTLY 0");
		return;
	}
	if ((fa > 0 && fb > 0) || (fa < 0 && fb < 0)) {
		printf("the conditions for False position has been violated as f(a)*f(b)>0\n");
		return;
	}
	for (int i = 1; i <= max; i++) {
		if (fa == fb) {
			printf("Calculations were stopped because f(a) equals f(b) so division by zero, by extension no root found.\n");
			return;
		}
		x1 = (a * fb - b * fa) / (fb - fa); //formula for false positon
		fx1 = f(coeff, degree, x1);
		if (!isfinite(x1) || !isfinite(fx1)) {
			printf("Calculations were stopped because it is an invalid value so no root found.\n");
			return;
		}
		if (fx1 == 0) {
			disp("False Position", coeff, degree, x1, i, "f is 0");
			return;
		}
		if (i > 1 && fabs(x1 - x0) < tolerance) {
			disp("False Position", coeff, degree, x1, i, "tolerance met");
			return;
		}
		x0 = x1;

		if ((fa > 0 && fx1 > 0) || (fa < 0 && fx1 < 0)) {
			a = x1; fa = fx1;
		}
		else {
			b = x1;
			fb = fx1;
		}

	}
	disp("False Position", coeff, degree, x1, max, "max iteration reached, tolerance NOT met");
}
void secant(double* coeff, int degree, double x0, double x1, double tolerance, int max) {
	double f0, f1, x2 = x1;

	for (int i = 1; i <= max; i++) {
		f0 = f(coeff, degree, x0);
		f1 = f(coeff, degree, x1);
		if (!isfinite(f0) || !isfinite(f1)) {
			printf("Stopped: invalid value. No root claimed.\n");
			return;
		}
		if (f1 == 0) {
			disp("Secant", coeff, degree, x1, i, "f is exactly 0");
			return;
		}
		if (fabs(f1 - f0) < 0.00000000000001) {
			printf("Stopped: f(x0) and f(x1) are basically equal,so its almost a division by zero and by extension no root.\n");
			return;
		}

		x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
		if (!isfinite(x2)) {
			printf("Calculation was stopped because of invalid value and therefore no root claimed.\n");
			return;
		}

		/* error = how much the estimate moved */
		if (fabs(x2 - x1) < tolerance) {
			disp("Secant", coeff, degree, x2, i, "tolerance met");
			return;
		}

		x0 = x1;
		x1 = x2;
	}
	disp("Secant", coeff, degree, x2, max, "max iteration reached, tolerance wasnt met");
}
void newton(double* coeff, int degree, double x, double tolerance, int max) {
	double fx, s, next = x;

	for (int i = 1; i <= max; i++) {
		fx = f(coeff, degree, x);
		s = deriv(coeff, degree, x);
		if (!isfinite(fx) || !isfinite(s)) {
			printf("Program was stopped because of invalid value and therefore no root found.\n");
			return;
		}
		if (fx == 0) {
			disp("Newton", coeff, degree, x, i, "f is 0");
			return;
		}
		if (fabs(s) < 0.000000000001) {
			printf("Program was stopped because the slope is almost 0, and the method cant continue and therefor no root found.\n");
			return;
		}

		next = x - fx / s;
		if (!isfinite(next)) {
			printf("Program was stopped because invalid value therefore no root claimed.\n");
			return;
		}

		/* error = how much the estimate moved */
		if (fabs(next - x) < tolerance) { disp("Newton", coeff, degree, next, i, "tolerance met"); return; }
		x = next;
	}
	disp("Newton", coeff, degree, next, max, "max iteration reached, tolerance wasnt met");
}

int main() {
	double coeff[6];
	int degree, choice, max;
	double number, tolerance, a, b;

	printf("welcome to the program, this program solves an equation f(x)=0 given f(x)");
	printf("\n for this program to work you need to enter the degree of the polynomial, up to degree 5");
	printf("\nyou will also need to enter the number of iterations");
	printf("\nthe program stops when the error is smaller than the tolerance (0.00001), or when the iteration limit is reached");
	printf("\nerror = |new estimate - old estimate| (half the interval width for Bisection)");
	printf("\n");

	do {
		number = numberin("degree(1-5): ");
		if (number < 1 || number>5 || number != (int)number)
			printf("the degree needs to be a whole number between 1-5 try again\n");

	} while (number < 1 || number > 5 || number != (int)number);
	degree = (int)number;

	do {
		coeff[0] = numberin("Coeffecient of the first term: ");
		if (coeff[0] == 0)
			printf("First term cant be zero because it means the degree is lower\n");
	} while (coeff[0] == 0);
	printf("now enter the coeffients of the other numbers\n");
	for (int i = 1; i <= degree; i++) {
		printf("coeffient of %dth term: ", i + 1);
		coeff[i] = numberin("");
	}
	do {
		number = numberin("1.Bisection 2. False Position 3. Secant 4. Newton choose one\n");
		if (number < 1 || number > 4 || number != (int)number) {
			printf("please pick a number from the given, aka. from 1-4\n");
		}
	} while (number < 1 || number > 4 || number != (int)number);
	choice = (int)number;
	if (choice == 1 || choice == 2) {
		printf("since you choose bisection/false position you need to enter an interval\n");
		a = numberin("Enter the Starting interval (a) = ");
		b = numberin("Enter the Ending interval (b) = ");
		if (a >= b) {
			printf("make sure that a is less than b so the interval makes sense\n");
			return 0;
		}
	}
	else if (choice == 3) {
		a = numberin("Initial Estimate x0= ");
		b = numberin("Secondary Estimate x1= ");
		if (a == b) {
			printf("intial estimate and secondary estimate needs to be different\n"); return 0;
		}
	}
	else {
		a = numberin("intial estimate x0= ");
		b = 0;/*because you only need x0 for newton*/
	}
	tolerance = 0.00001;

	do {
		number = numberin("Enter the maximum iterations= ");
		if (number < 1 || number != (int)number) {
			printf("Make sure the number is positive\n");
		}
	} while (number < 1 || number != (int)number);
	max = (int)number;

	if (choice == 1) Bisection(coeff, degree, a, b, tolerance, max);
	else if (choice == 2) false_position(coeff, degree, a, b, tolerance, max);
	else if (choice == 3) secant(coeff, degree, a, b, tolerance, max);
	else newton(coeff, degree, a, tolerance, max);

	return 0;
}