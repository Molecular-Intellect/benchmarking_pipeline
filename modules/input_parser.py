"""
Box A: CLI Input Handler
Parses command-line natural language input
"""

import logging
from datetime import datetime
from typing import Dict

logger = logging.getLogger(__name__)

def parse_user_input(user_input: str) -> Dict:
    """
    Parse natural language input from CLI into a ParseRequest
    
    Args:
        user_input: Natural language design request from user
        
    Returns:
        ParseRequest dictionary
    """
    
    # Create parse request
    parse_request = {
        "request_id": f"req_{datetime.now().strftime('%Y%m%d_%H%M%S')}",
        "timestamp": datetime.now().isoformat(),
        "natural_language": user_input,
        "metadata": {
            "source": "cli",
            "version": "1.0.0"
        }
    }
    
    logger.info(f"Created parse request: {parse_request['request_id']}")
    
    return parse_request