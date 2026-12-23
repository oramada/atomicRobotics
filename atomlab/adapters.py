"""Interfaces that the full mission backend must supply. Never fabricate missing evidence."""
from typing import Protocol, Callable, Any
from dataclasses import dataclass
import numpy as np
from .io import Body

@dataclass(frozen=True)
class State:
    xyz: np.ndarray
    velocity: np.ndarray
    spin: np.ndarray
    activation: np.ndarray
    scene: Any
    clock: float
    energy: float
    directors: np.ndarray | None = None
    field: np.ndarray | None = None

@dataclass(frozen=True)
class Observation:
    instruction: np.ndarray
    delayed_depth: np.ndarray
    visible_pose: np.ndarray
    normal_load: float
    available_energy: float
    timestamp: float

class World(Protocol):
    def launch(self, body:Body, source_id:int, tier:int, stratum:int)->State: ...
    def observe(self, state:State)->Observation: ...
    def event_margins(self, start:State, end:State)->dict[str,float]: ...

class Mechanics(Protocol):
    # This interface intentionally accepts no segmentation or controller state.
    def advance(self, state:State, material:np.ndarray, command:float, dt:float)->tuple[State,dict[str,float]]: ...

class Optimizer(Protocol):
    def propose(self, tier:int, seed:int)->Body: ...
    def learn(self, development_sources:list[int], evaluator:Callable)->dict: ...

class Assays(Protocol):
    def paired_response(self,body:Body,source_id:int,context_id:int)->tuple[np.ndarray,np.ndarray,np.ndarray]: ...

class IntegratedSubstrate(Protocol):
    """A solver instance binds its law at construction. Auxiliary states must checkpoint."""
    def start(self,body:Body,source:int)->State: ...
    def advance(self,state:State,material:np.ndarray,command:float,dt:float)->tuple[State,dict[str,float]]: ...
    def checkpoint(self,state:State)->bytes: ...
    def restore(self,record:bytes)->State: ...

class InterventionService(Protocol):
    def blind_motion(self,body:Body,source:int,context:int)->tuple[np.ndarray,np.ndarray]: ...
    def edit_pair(self,source:int,lock:dict)->tuple[float,float]: ...
    def triple(self,template:Body,layout_id:int)->np.ndarray: ...
