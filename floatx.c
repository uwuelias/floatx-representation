#include "floatx.h"
#include <assert.h>
#include <limits.h> // for CHAR_BIT - number of bits per byte
#include <math.h>	// for isinf and isnan
#include "bitFields.h"

floatx doubleToFloatx(double val, int totBits, int expBits)
{
	assert(totBits <= 64 && totBits >= 3);
	assert(expBits >= 1 && expBits <= (totBits - 2));

	union
	{
		double d;
		unsigned long bits;
	} converter;

	int fracBits = totBits - expBits - 1;
	int floatxBias = (1 << (expBits - 1)) - 1; // bias = (2^(expBits - 1)) - 1

	// extract bits from val (double)
	converter.d = val;
	int sign = (converter.bits >> 63) & 1;
	int exp = (converter.bits >> 52) & 0x7ff;
	unsigned long frac = converter.bits & ((1ULL << 52) - 1);

	unsigned long res = 0;

	// handle special cases
	if (isnan(val))
	{
		setBitFld(fracBits, expBits, (1 << expBits) - 1, &res);
		setBitFld(0, fracBits, 1ULL << (fracBits - 1), &res);
		setBit(totBits - 1, sign, &res);
		return res;
	}

	if (isinf(val))
	{
		setBitFld(fracBits, expBits, (1 << expBits) - 1, &res);
		setBitFld(0, fracBits, 0, &res);
		setBit(totBits - 1, sign, &res);
		return res;
	}

	if (val == 0.0)
	{
		setBitFld(0, fracBits, 0, &res);
		setBitFld(fracBits, expBits, 0, &res);
		setBit(totBits - 1, sign, &res);
		return res;
	}

	// rebias exp from double to floatx
	int unbiasedExp = exp - 1023;
	int newExp = unbiasedExp + floatxBias;

	unsigned long fracField;

	// check for overflow
	if (newExp >= (1 << expBits) - 1)
	{
		setBitFld(fracBits, expBits, (1 << expBits) - 1, &res);
		setBitFld(0, fracBits, 0, &res);
		setBit(totBits - 1, sign, &res);
		return res;
	}

	// check for underflow
	if (newExp <= 0)
	{
		if (newExp < -fracBits)
		{
			setBitFld(0, fracBits, 0, &res);
			setBitFld(fracBits, expBits, 0, &res);
			setBit(totBits - 1, sign, &res);
			return res;
		}
		// shift frac right to make subnormal
		int shift = 1 - newExp;
		unsigned long mant = (1ULL << 52) | frac;
		fracField = mant >> (52 - fracBits + shift);
		setBitFld(fracBits, expBits, 0, &res); // exp = 0 (subnormal)
	}
	else
	{
		// normalized
		fracField = frac >> (52 - fracBits);
		setBitFld(fracBits, expBits, newExp, &res);
	}

	// frac field
	setBitFld(0, fracBits, fracField, &res);
	// sign bit
	setBit(totBits - 1, sign, &res);

	return res;
}
