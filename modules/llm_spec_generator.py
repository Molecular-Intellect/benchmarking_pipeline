"""
Box B: LLM Spec Parser
Uses GPT-5-mini with structured outputs to parse natural language into DesignSpec
"""

import json
import logging
from typing import Dict
import os

logger = logging.getLogger(__name__)

def parse_with_llm(parse_request: Dict, config: Dict) -> Dict:
    """
    Parse natural language into structured DesignSpec using GPT-5-mini

    Args:
        parse_request: ParseRequest from Box A
        config: Configuration dictionary

    Returns:
        DesignSpec dictionary
    """

    # Import OpenAI (required)
    from openai import OpenAI

    # Initialize OpenAI client
    api_key = config.get('openai', {}).get('api_key', '')
    if not api_key:
        raise ValueError("OpenAI API key not found in configuration. Please set OPENAI_API_KEY in .env file")

    client = OpenAI(api_key=api_key)

    # Define the JSON schema for structured output
    design_spec_schema = {
        "type": "object",
        "properties": {
            "request_id": {"type": "string"},
            "target": {
                "type": "object",
                "properties": {
                    "name": {"type": "string"}
                },
                "required": ["name"],
                "additionalProperties": False
            },
            "epitope": {
                "type": "object",
                "properties": {
                    "type": {"type": "string", "enum": ["specific", "domain", "surface", "any"]},
                    "description": {"type": "string"},
                    "user_residues": {
                        "type": ["array", "null"],
                        "items": {"type": "integer"},
                        "description": "User-specified epitope residue numbers (optional)"
                    }
                },
                "required": ["type", "description", "user_residues"],
                "additionalProperties": False
            },
            "design_goals": {
                "type": "object",
                "properties": {
                    "affinity": {"type": "string", "enum": ["high", "moderate", "any"]},
                    "specificity": {"type": "string", "enum": ["high", "moderate", "any"]},
                    "stability": {"type": "string", "enum": ["high", "moderate", "any"]},
                    "developability": {"type": "string", "enum": ["high", "moderate", "any"]}
                },
                "required": ["affinity", "specificity", "stability", "developability"],
                "additionalProperties": False
            },
            "num_candidates": {"type": "integer", "minimum": 1, "maximum": 100}
        },
        "required": ["request_id", "target", "epitope", "design_goals", "num_candidates"],
        "additionalProperties": False
    }

    # Create the system prompt
    system_prompt = """You are an expert at parsing antibody design requests.
    Parse the user's natural language request into a structured design specification.
    Extract the target name, epitope description (if mentioned), design goals (affinity, specificity, stability),
    and the number of antibody candidates requested.

    IMPORTANT: If the user specifies epitope residues, extract them as user_residues array:
    - "residues 100-120" or "positions 100 to 120" → user_residues: [100,101,102,...,120]
    - "residues 50, 55, 60, 65" → user_residues: [50,55,60,65]
    - "residue 444 through 452" → user_residues: [444,445,446,447,448,449,450,451,452]
    - If NO specific residues mentioned → user_residues: null

    Do NOT add database IDs - only extract what the user explicitly mentions."""

    # Create the user prompt
    user_prompt = f"""Parse this antibody design request into a structured specification:

    Request: {parse_request['natural_language']}
    Request ID: {parse_request['request_id']}

    Return a JSON object with target info, epitope description, design goals, and number of candidates."""

    # Call OpenAI API with structured output using GPT-5-mini
    # Build request parameters
    request_params = {
        "model": config.get('openai', {}).get('model', 'gpt-5-mini-2025-08-07'),
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_prompt}
        ],
        "response_format": {
            "type": "json_schema",
            "json_schema": {
                "name": "design_spec",
                "strict": True,
                "schema": design_spec_schema
            }
        },
        # Some frontier models require max_completion_tokens instead of max_tokens
        "temperature": config.get('openai', {}).get('temperature', 1),
        "max_completion_tokens": config.get('openai', {}).get('max_completion_tokens', 4096)
    }

    response = client.chat.completions.create(**request_params)

    # Parse the response
    design_spec = json.loads(response.choices[0].message.content)

    logger.info(f"Successfully parsed design spec with OpenAI GPT-5-mini")
    return design_spec
