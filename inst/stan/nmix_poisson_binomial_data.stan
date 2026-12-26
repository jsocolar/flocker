int<lower=1> ff_nunit;
int<lower=1> ff_ncoef;
array[ff_nunit + 1] int<lower=1> ff_unit_offsets;
array[ff_nunit + 1] int<lower=1> ff_coef_offsets;
array[ff_nunit] int<lower=0> ff_max_count;
vector[ff_nunit] ff_log_factorial;
vector[ff_ncoef] ff_log_coef;
vector[ff_ncoef] ff_coef_power;
