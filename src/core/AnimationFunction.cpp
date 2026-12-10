#include "AnimationFunction.h"

#include <algorithm>
#include <cmath>

CAnimationFunction::CAnimationFunction(Type type, int steps, double amplitude)
	: mType(type), mSteps(std::max(steps, 2)), mAmplitude(amplitude)
{
}

double CAnimationFunction::next()
{
	constexpr double pi = 3.14159265358979323846;
	const double t = static_cast<double>(mStep) / mSteps; // 0 <= t < 1
	double w = 0;
	switch (mType)
	{
	case Type::Linear:
		w = 2 * t - 1;
		break;
	case Type::PositiveLinear:
		w = t;
		break;
	case Type::Triangle:
		w = t < 0.25 ? 4 * t : (t < 0.75 ? 2 - 4 * t : 4 * t - 4);
		break;
	case Type::Sine:
		w = std::sin(2 * pi * t);
		break;
	case Type::PositiveTriangle:
		w = t < 0.5 ? 2 * t : 2 - 2 * t;
		break;
	case Type::PositiveSine:
		w = (1 - std::cos(2 * pi * t)) / 2;
		break;
	}
	if (++mStep >= mSteps)
	{
		mStep = 0;
		mCycleDone = true;
	}
	return w * mAmplitude;
}
