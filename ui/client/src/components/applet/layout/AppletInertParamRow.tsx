import { Box } from '@mui/material';
import { useEffect, useRef } from 'react';
import { AppletParamRow } from '../AppletParamRow';

const noChange = () => {
  return undefined;
};

// A parameter in the layout editor: the real row, which a mouse or the keyboard cannot reach.
export const AppletInertParamRow = ({
  label,
  value,
}: {
  label: string,
  value: any,
}) => {
  const ref = useRef<HTMLDivElement>(null);

  // React 18 has no inert prop, so it is set on the element.
  useEffect(() => {
    ref.current?.setAttribute('inert', '');
  }, []);

  return (
    <Box ref={ref} style={{ pointerEvents: 'none' }}>
      <AppletParamRow label={label} value={value} setValue={noChange} />
    </Box>
  );
};
