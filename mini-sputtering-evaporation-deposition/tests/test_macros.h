#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED: %s\n", m); return; } while(0)
#define CHECK(c, m) do { if (!(c)) { FAIL(m); return; } } while(0)
#define CHECK_CLOSE(a,b,tol,m) do { if (fabs((a)-(b))>(tol)) { printf("FAILED: %s (%.6e vs %.6e)\n",m,a,b); return; } } while(0)
