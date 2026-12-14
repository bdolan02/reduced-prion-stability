#pragma once
// Edges in 1/64 units of 40000 gamma, followed by bounds checked by flight.py.
constexpr int edges[]={19,24,32,48,64,96,128,192,256,384,512,768,1024,1280,1536,1792,2048};
constexpr int topB[]={31,29,28,25,24,22,21,20,19,18,17,16,16,15,15,15};
constexpr int leftA[]={1368,1212,1044,848,736,600,520,428,372,304,268,220,196,176,160,152};
constexpr int middleA[]={872,764,652,524,452,364,316,256,224,184,160,136,120,108,100,96};
constexpr int rightA[]={596,512,428,332,280,220,188,148,128,104,88,76,64,60,56,52};
