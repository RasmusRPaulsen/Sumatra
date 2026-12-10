#ifndef ANIMATIONFUNCTION_H
#define ANIMATIONFUNCTION_H

//! The animation weight over one cycle, as in the original Sumatra's "Animate mode"
/** Each call to next() advances one step. The weight is multiplied by the amplitude. */
class CAnimationFunction
{
public:
	enum class Type
	{
		Linear,           //!< -1 to 1, then jumps back
		PositiveLinear,   //!< 0 to 1, then jumps back
		Triangle,         //!< 0, 1, 0, -1, 0
		Sine,             //!< sin over one period
		PositiveTriangle, //!< 0, 1, 0
		PositiveSine      //!< (1 - cos) / 2: 0, 1, 0
	};

	CAnimationFunction(Type type = Type::Triangle, int steps = 60, double amplitude = 1.0);

	//! The weight of the current step; advances to the next step
	double next();

	//! True once a full cycle has been played
	bool cycleDone() const { return mCycleDone; }

	int steps() const { return mSteps; }

private:
	Type mType;
	int mSteps;
	double mAmplitude;
	int mStep = 0;
	bool mCycleDone = false;
};

#endif // ANIMATIONFUNCTION_H
