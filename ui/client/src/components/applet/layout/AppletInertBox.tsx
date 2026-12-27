import { Box } from '@mui/material';
import { ReactNode, useEffect, useRef } from 'react';

// A box whose content a mouse or the keyboard cannot reach.
export const AppletInertBox = ({
  children,
}: {
  children: ReactNode,
}) => {
  const ref = useRef<HTMLDivElement>(null);

  // React 18 has no inert prop, so it is set on the element.
  useEffect(() => {
    ref.current?.setAttribute('inert', '');
  }, []);

  return (
    <Box ref={ref} style={{ pointerEvents: 'none' }} sx={{ display: 'flex', alignItems: 'center', flexGrow: 1, minWidth: 0 }}>
      {children}
    </Box>
  );
};
